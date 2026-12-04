classdef ConservationLawAssembly < handle
    %CONSERVATIONLAWASSEMBLY Nonlinear conservative DG on affine cells.
    %   residual(C,t,p) returns dC/dt, with C ng-by-components. Physical
    %   samples are components-by-points and Flux(X,t,U) is m-by-d-by-nq.
    %   Each canonical interior/periodic facet has one numerical flux, with
    %   opposite weak loads on its cells. No global system Jacobian is built.
    %
    %   prepare captures a numerical snapshot of the geometry and basis.
    %   Declared mathematical changes between calls rebuild the snapshot;
    %   changes during an operation invalidate it and fail. Model callbacks and
    %   trial states are never cached. maxBytes bounds a conservative numeric
    %   array model, including prepared arrays and residual workspace; it is
    %   not an allocator/process peak guarantee.
    properties (SetAccess=private)
        Space
        NumericalFlux
        BoundaryType
        QuadratureDegree
        MaxBytes
        PreparedBytes = 0
        Prepared = false
    end
    properties (Access=private)
        Cells = {}
        Facets = {}
        NGlobal = 0
        NLocal = 0
        Dimensions = 0
        Degree = 0
        LargestRule = 0
        Running = false
        PreparedIdentity = []
    end
    methods
        function obj=ConservationLawAssembly(space,numericalFlux,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                numericalFlux (1,1) mdemat.custom.dg.NumericalFlux = mdemat.custom.dg.RusanovFlux()
                options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["periodic","outflow","exterior"])} = "periodic"
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 128*1024^2
            end
            if space.Conformity~="L2"||space.Element.ValueShape~=1|| ...
                    ~ismember(space.NDims,1:3)|| ...
                    ~(isa(space.Mesh,'mdemat.data.mesh.Grid')||isa(space.Mesh,'mdemat.data.mesh.Triangulation'))
                error('mdemat:dg:ConservationSpace','Use a scalar L2 basis on one-to-three-dimensional affine Grid/Triangulation cells; system components are columns.');
            end
            degree=space.Element.EmbeddedSuperdegree;
            if ~(isnumeric(degree)&&isscalar(degree)&&isreal(degree)&&isfinite(degree)&&degree>=0&&degree==fix(degree))
                error('mdemat:dg:ConservationSpace','A finite polynomial degree is required.');
            end
            q=options.quadratureDegree;
            if isempty(q),q=3*degree+2;end
            if ~(isnumeric(q)&&isscalar(q)&&isreal(q)&&isfinite(q)&&q>=0&&q==fix(q))
                error('mdemat:dg:ConservationQuadrature','quadratureDegree must be a nonnegative integer.');
            end
            obj.Space=space;obj.NumericalFlux=numericalFlux;
            obj.BoundaryType=options.boundaryType;obj.QuadratureDegree=double(q);
            obj.MaxBytes=options.maxBytes;obj.Degree=degree;
            % Defer virtual preparation until the concrete subclass is fully
            % constructed; special methods may configure its actual stages.
        end
    end
    methods (Sealed)
        function identity=algorithmIdentity(obj)
            parameters=obj.algorithmParameters();
            if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
                error('mdemat:dg:ConservationIdentity','Declare mathematical parameters as a scalar ordinary-value record.');
            end
            identity=struct('Class',class(obj),'Version',1,'BoundaryType',obj.BoundaryType, ...
                'QuadratureDegree',obj.QuadratureDegree,'Flux',obj.NumericalFlux.methodIdentity(), ...
                'Parameters',parameters);
        end
        function prepare(obj)
            obj.assertIdle();
            obj.Running=true;guard=onCleanup(@()obj.endEvaluation());
            identity=obj.currentIdentity();
            space=obj.Space;d=space.NDims;nl=space.NLocalDofs;ne=space.NMeshElements;
            [xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,obj.QuadratureDegree);
            scratch=32*(d+1)^2*nl*numel(w)+32*nl^2;
            obj.checkBudget(scratch);
            cells=cell(1,ne);used=numericBytes(xi)+numericBytes(w);
            for e=1:ne
                obj.checkBudget(used+scratch);
                cells{e}=obj.prepareCell(e,xi,w);
                validateCell(cells{e},nl,d,numel(w));
                used=used+numericBytes(cells{e});
                obj.checkBudget(used+scratch);
            end
            partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,obj.BoundaryType);
            topology=space.Topology;f=topology.Facets;nf=numel(f.IsBoundary);
            facets=cell(1,nf);count=0;largest=numel(w);
            for id=1:nf
                if f.IsBoundary(id)&&partners(id)>0&&partners(id)<id,continue;end
                left=f.Cells(id,1);lf=f.LocalFaces(id,1);
                face=obj.prepareFacet(space.cellGeometry(left),lf,partners);
                face.LeftCell=left;face.LeftIds=cells{left}.Ids;
                face.RightCell=face.Neighbor;face.RightIds=[];
                if face.Neighbor>0,face.RightIds=cells{face.Neighbor}.Ids;end
                validateFacet(face,nl,d);
                count=count+1;facets{count}=face;largest=max(largest,numel(face.Weights));
                used=used+numericBytes(face);obj.checkBudget(used+scratch);
            end
            % Commit the entire prepared definition only after every stage
            % succeeds. A failed reprepare leaves the previous snapshot.
            obj.assertIdentity(identity);
            obj.Cells=cells;obj.Facets=facets(1:count);obj.PreparedBytes=used;
            obj.NGlobal=space.NGlobalDofs;obj.NLocal=nl;obj.Dimensions=d;
            obj.LargestRule=largest;obj.PreparedIdentity=identity;obj.Prepared=true;
            clear guard
        end

        function [rate,report]=residual(obj,coefficients,time,problem)
            arguments
                obj
                coefficients (:,:) double {mustBeReal,mustBeFinite}
                time (1,1) double {mustBeReal,mustBeFinite}
                problem (1,1) struct
            end
            obj.assertIdle();obj.ensurePrepared();
            m=obj.validateState(coefficients);obj.validateProblem(problem,m);
            obj.checkBudget(obj.PreparedBytes+16*obj.NGlobal*m+ ...
                16*m*(4*obj.Dimensions*obj.LargestRule+6*obj.LargestRule+obj.NLocal));
            obj.Running=true;guard=onCleanup(@()obj.endEvaluation());
            identity=obj.PreparedIdentity;
            rate=zeros(size(coefficients));sourceIntegral=zeros(1,m);boundaryFlux=zeros(1,m);
            for e=1:numel(obj.Cells)
                cell=obj.Cells{e};
                [load,integral]=obj.assembleVolumeResidual(cell,coefficients(cell.Ids,:),time,problem);
                validateLoad(load,obj.NLocal,m);validateLoad(integral,1,m);
                rate(cell.Ids,:)=load;sourceIntegral=sourceIntegral+integral;
            end
            for k=1:numel(obj.Facets)
                face=obj.Facets{k};flux=obj.evaluateNumericalFlux(face,coefficients,time,problem);
                validateLoad(flux,m,numel(face.Weights));
                rate(face.LeftIds,:)=rate(face.LeftIds,:)-(conj(face.Values).*face.Weights)*flux.';
                if face.RightCell>0
                    rate(face.RightIds,:)=rate(face.RightIds,:)+(conj(face.OtherValues).*face.Weights)*flux.';
                else
                    boundaryFlux=boundaryFlux+face.Weights*flux.';
                end
            end
            for e=1:numel(obj.Cells)
                cell=obj.Cells{e};candidate=obj.applyMassInverse(cell,rate(cell.Ids,:));
                validateLoad(candidate,obj.NLocal,m);rate(cell.Ids,:)=candidate;
            end
            obj.assertIdentity(identity);
            if nargout>1
                massRate=obj.integrateValues(rate);
                report=struct('ComponentMassRate',massRate,'SourceIntegral',sourceIntegral, ...
                    'OutwardBoundaryFlux',boundaryFlux,'ConservationDefect',massRate+boundaryFlux-sourceIntegral, ...
                    'CanonicalFacets',numel(obj.Facets),'BoundaryType',obj.BoundaryType, ...
                    'QuadratureDegree',obj.QuadratureDegree,'PreparedNumericBytes',obj.PreparedBytes);
            end
            clear guard
        end

        function value=integral(obj,coefficients)
            arguments
                obj
                coefficients (:,:) double {mustBeReal,mustBeFinite}
            end
            obj.ensurePrepared();obj.validateState(coefficients);
            identity=obj.PreparedIdentity;value=obj.integrateValues(coefficients);
            obj.assertIdentity(identity);
        end

        function [step,report]=suggestStep(obj,coefficients,time,problem,cfl)
            %SUGGESTSTEP Recompute a geometric wave-speed scale from this state.
            % This is not a stability certificate for arbitrary high-order
            % spaces, source terms or time integrators.
            arguments
                obj
                coefficients (:,:) double {mustBeReal,mustBeFinite}
                time (1,1) double {mustBeReal,mustBeFinite}
                problem (1,1) struct
                cfl (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
            end
            obj.assertIdle();obj.ensurePrepared();m=obj.validateState(coefficients);obj.validateProblem(problem,m);
            obj.Running=true;guard=onCleanup(@()obj.endEvaluation());
            identity=obj.PreparedIdentity;totals=zeros(numel(obj.Cells),1);
            for k=1:numel(obj.Facets)
                face=obj.Facets{k};[left,right]=obj.traceStates(face,coefficients,time,problem);
                speed=obj.evaluateWaveSpeed(problem,face.Coordinates,time,left,right,face.Normal);
                value=sum(face.Weights)*max(speed,[],'all');
                totals(face.LeftCell)=totals(face.LeftCell)+value;
                if face.RightCell>0,totals(face.RightCell)=totals(face.RightCell)+value;end
            end
            volumes=cellfun(@(c)c.Volume,obj.Cells).';
            maximum=max((2*obj.Degree+1)*totals./volumes);
            if maximum==0,step=Inf;else,step=cfl/maximum;end
            if isnan(step)||step<=0,error('mdemat:dg:ConservationStep','The characteristic scale has no positive representable time step.');end
            obj.assertIdentity(identity);
            report=struct('Rate',maximum,'SuggestedStep',step,'Cfl',cfl,'StabilityCertified',false, ...
                'Formula','CFL*min_K volume(K)/((2p+1)*sum_F area(F)*max(alpha_F))', ...
                'Scope','Recomputed from this accepted state; source/time-integrator stability is separate');
            clear guard
        end
    end
    methods (Access=protected)
        function parameters=algorithmParameters(~),parameters=struct();end
        function cell=prepareCell(obj,id,xi,w)
            geometry=obj.Space.cellGeometry(id);
            table=obj.tabulateVolume(xi,id);
            nl=obj.Space.NLocalDofs;d=obj.Space.NDims;nq=numel(w);
            V=reshape(table.Values,nl,nq);G=reshape(table.Gradients,nl,d,nq);
            weights=reshape(w,1,[])*abs(geometry.Determinant);
            mass=(conj(V).*weights)*V.';factor=obj.factorMass(mass);
            cell=struct('Ids',obj.Space.dofIndices(id),'Coordinates',geometry.Origin+geometry.Jacobian*xi, ...
                'Values',V,'Gradients',G,'Weights',weights,'MassFactor',factor, ...
                'IntegralWeights',V*weights.','Volume',sum(weights));
        end
        function table=tabulateVolume(obj,xi,id)
            table=mdemat.common.fem.cellTabulation(obj.Space,xi,elements=id,derivativeOrder=1);
        end
        function factor=factorMass(~,mass)
            [factor,status]=chol((mass+mass')/2);
            if status~=0,error('mdemat:dg:ConservationMass','The physical cell mass must be positive definite.');end
        end
        function face=prepareFacet(obj,geometry,localFace,partners)
            face=mdemat.custom.dg.internal.recipeFace(obj.Space,geometry,localFace,obj.QuadratureDegree,partners);
        end
        function [load,sourceIntegral]=assembleVolumeResidual(obj,cell,local,time,problem)
            m=size(local,2);U=local.'*cell.Values;
            F=obj.evaluatePhysicalFlux(problem,cell.Coordinates,time,U);
            S=obj.evaluateSource(problem,cell.Coordinates,time,U);
            load=(conj(cell.Values).*cell.Weights)*S.';
            for j=1:obj.Dimensions
                gradient=reshape(cell.Gradients(:,j,:),obj.NLocal,[]);
                flux=reshape(F(:,j,:),m,[]);
                load=load+(conj(gradient).*cell.Weights)*flux.';
            end
            sourceIntegral=cell.Weights*S.';
        end
        function flux=evaluateNumericalFlux(obj,face,C,time,problem)
            [left,right]=obj.traceStates(face,C,time,problem);
            FL=obj.evaluatePhysicalFlux(problem,face.Coordinates,time,left);
            X=face.Coordinates;if face.RightCell>0,X=face.OtherCoordinates;end
            FR=obj.evaluatePhysicalFlux(problem,X,time,right);
            speed=obj.evaluateWaveSpeed(problem,face.Coordinates,time,left,right,face.Normal);
            flux=obj.NumericalFlux.evaluate(left,right,FL,FR,face.Normal,speed);
        end
        function [left,right]=traceStates(obj,face,C,time,problem)
            left=C(face.LeftIds,:).'*face.Values;
            if face.RightCell>0,right=C(face.RightIds,:).'*face.OtherValues;
            else,right=obj.exteriorState(problem,face.Coordinates,time,left,face.Normal);end
        end
        function value=exteriorState(~,problem,X,time,left,normal)
            if string(problem.BoundaryType)=="outflow",value=left;
            else,value=problem.BoundaryState(X,time,left,normal);end
            validateLoad(value,size(left,1),size(X,2));value=double(value);
        end
        function value=evaluatePhysicalFlux(obj,problem,X,time,U)
            value=problem.Flux(X,time,U);
            if ~isnumeric(value)||~isreal(value)||ndims(value)>3|| ...
                    size(value,1)~=size(U,1)||size(value,2)~=obj.Dimensions|| ...
                    size(value,3)~=size(U,2)||numel(value)~=numel(U)*obj.Dimensions||any(~isfinite(value),'all')
                error('mdemat:dg:ConservationFlux','Flux must return finite real m-by-d-by-nq samples.');
            end
            value=double(value);
        end
        function value=evaluateSource(~,problem,X,time,U)
            if ~isfield(problem,'Source')||isempty(problem.Source),value=zeros(size(U));
            elseif isa(problem.Source,'function_handle'),value=problem.Source(X,time,U);
            else,value=repmat(problem.Source,1,size(X,2));end
            validateLoad(value,size(U,1),size(X,2));value=double(value);
        end
        function value=evaluateWaveSpeed(~,problem,X,time,left,right,normal)
            value=problem.WaveSpeed(X,time,left,right,normal);
            if ~isnumeric(value)||~isreal(value)||~isequal(size(value),[1,size(X,2)])|| ...
                    any(~isfinite(value),'all')||any(value<0,'all')
                error('mdemat:dg:ConservationWaveSpeed','WaveSpeed must return finite nonnegative 1-by-nq characteristic bounds.');
            end
            value=double(value);
        end
        function value=applyMassInverse(~,cell,load)
            value=cell.MassFactor\(cell.MassFactor'\load);
        end
    end
    methods (Access=private)
        function ensurePrepared(obj)
            if obj.Prepared&&~isequaln(obj.PreparedIdentity,obj.currentIdentity()),obj.invalidate();end
            if ~obj.Prepared,obj.prepare();end
        end
        function identity=currentIdentity(obj)
            identity=struct('Space',obj.Space.Identity,'Element',obj.Space.Element.algorithmIdentity(), ...
                'Algorithm',obj.algorithmIdentity());
            if isprop(obj.Space.Mesh,'FaceToFaceTable'),identity.PeriodicFaces=obj.Space.Mesh.FaceToFaceTable;end
        end
        function assertIdentity(obj,expected)
            if ~isequaln(expected,obj.currentIdentity())
                obj.invalidate();
                error('mdemat:dg:ConservationConfigurationChanged','Spatial mathematics changed during a conservation-law operation.');
            end
        end
        function invalidate(obj)
            obj.Cells={};obj.Facets={};obj.PreparedBytes=0;obj.PreparedIdentity=[];obj.Prepared=false;
        end
        function m=validateState(obj,C)
            m=size(C,2);
            if size(C,1)~=obj.NGlobal||m<1
                error('mdemat:dg:ConservationState','Coefficients must be ng-by-components.');
            end
        end
        function validateProblem(obj,p,m)
            required={'Components','Flux','WaveSpeed','BoundaryType'};
            if ~all(isfield(p,required))||~isequal(p.Components,m)|| ...
                    ~isa(p.Flux,'function_handle')||~isa(p.WaveSpeed,'function_handle')|| ...
                    ~isequal(string(p.BoundaryType),obj.BoundaryType)
                error('mdemat:dg:ConservationProblem','Bind matching component count, flux, characteristic bound and prepared boundary type.');
            end
            if obj.BoundaryType=="exterior"&& ...
                    (~isfield(p,'BoundaryState')||~isa(p.BoundaryState,'function_handle'))
                error('mdemat:dg:ConservationBoundary','Exterior boundaries need BoundaryState(X,t,Uminus,n).');
            end
        end
        function value=integrateValues(obj,C)
            value=zeros(1,size(C,2));
            for e=1:numel(obj.Cells)
                cell=obj.Cells{e};value=value+cell.IntegralWeights.'*C(cell.Ids,:);
            end
        end
        function checkBudget(obj,bytes)
            if ~isfinite(bytes)||bytes>obj.MaxBytes
                error('mdemat:dg:ConservationBudget','Prepared DG arrays or the requested residual workspace exceed maxBytes.');
            end
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:dg:ConservationRunning','A conservation-law assembly cannot be reentered or rebuilt during evaluation.');end
        end
        function endEvaluation(obj)
            obj.Running=false;
            % Preserve the original failure while discarding stale arrays.
            if obj.Prepared
                try
                    if ~isequaln(obj.PreparedIdentity,obj.currentIdentity()),obj.invalidate();end
                catch
                    obj.invalidate();
                end
            end
        end
    end
end

function validateCell(cell,nl,d,nq)
validateLoad(cell.Values,nl,nq);
validateLoad(cell.Coordinates,d,nq);
validateLoad(cell.MassFactor,nl,nl);
validateLoad(cell.Weights,1,nq);
validateLoad(cell.IntegralWeights,nl,1);
if ~isnumeric(cell.Gradients)||~isreal(cell.Gradients)|| ...
        size(cell.Gradients,1)~=nl||size(cell.Gradients,2)~=d||size(cell.Gradients,3)~=nq|| ...
        numel(cell.Gradients)~=nl*d*nq||any(~isfinite(cell.Gradients),'all')|| ...
        ~(isscalar(cell.Volume)&&isreal(cell.Volume)&&isfinite(cell.Volume)&&cell.Volume>0)
    error('mdemat:dg:ConservationStage','A prepared cell returned invalid derivative or volume data.');
end
end
function validateFacet(face,nl,d)
nq=numel(face.Weights);validateLoad(face.Values,nl,nq);validateLoad(face.Coordinates,d,nq);
validateLoad(face.Weights,1,nq);validateLoad(face.Normal,d,1);
if face.Neighbor>0,validateLoad(face.OtherValues,nl,nq);validateLoad(face.OtherCoordinates,d,nq);end
end
function validateLoad(value,rows,columns)
if ~isnumeric(value)||~isreal(value)||~isequal(size(value),[rows,columns])||any(~isfinite(value),'all')
    error('mdemat:dg:ConservationStage','A conservation-law stage returned invalid real component or point axes.');
end
end
function bytes=numericBytes(value)
if isnumeric(value)||islogical(value)
    entry=whos('value');bytes=entry.bytes;
elseif isstruct(value)
    bytes=0;names=fieldnames(value);
    for k=1:numel(value)
        for j=1:numel(names),bytes=bytes+numericBytes(value(k).(names{j}));end
    end
elseif iscell(value)
    bytes=0;for k=1:numel(value),bytes=bytes+numericBytes(value{k});end
else,bytes=0;
end
end
