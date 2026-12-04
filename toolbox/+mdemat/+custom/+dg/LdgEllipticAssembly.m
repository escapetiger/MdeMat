classdef LdgEllipticAssembly < handle
    %LDGELLIPTICASSEMBLY Physical weighted LDG for -div(K grad u)+b.grad u+c*u.
    %   q_j=B_j*u+g_j; A=sum B_i'*H_ij*B_j+sum T_j*B_j+R+P.
    %   H_ij=integral K_ij*conj(phi)*phi and T_j=integral b_j*conj(phi)*phi.
    %   Opposite alternating traces give a single-valued numerical flux.
    %   Dirichlet data enters the gradient lift; natural outward K*grad(u)
    %   and Robin n.K.grad(u)+alpha*u enter physical boundary loads.
    %   Coefficients are fixed until reset; source/trace callbacks are not cached.
    properties (SetAccess=private)
        Space
        BoundaryType
        DirichletFacets
        NeumannFacets
        RobinFacets
        Coefficient
        Reaction
        Drift
        RobinCoefficient
        Penalty
        InteriorPenalty
        QuadratureDegree
        MaxBytes
        FluxDirection
    end
    properties (Access=private)
        Cache = struct()
        Running = false
    end
    methods
        function obj=LdgEllipticAssembly(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.reaction = 0
                options.drift = 0
                options.boundaryType (1,1) string {mustBeMember(options.boundaryType,["mixed","dirichlet","periodic"])} = "mixed"
                options.dirichletFacets (1,:) double = find(space.Topology.Facets.IsBoundary).'
                options.neumannFacets (1,:) double = []
                options.robinFacets (1,:) double = []
                options.robinCoefficient = 1
                options.penalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1
                options.interiorPenalty (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
                options.quadratureDegree = []
                options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 256*1024^2
            end
            if space.Conformity~="L2"||space.Element.ValueShape~=1||~ismember(space.NDims,1:3)
                error('mdemat:elliptic:DGSpace','Weighted LDG requires a scalar L2 space in one to three dimensions.');
            end
            obj.Space=space;obj.Coefficient=options.coefficient;obj.Reaction=options.reaction;
            obj.Drift=options.drift;obj.RobinCoefficient=options.robinCoefficient;
            obj.BoundaryType=options.boundaryType;obj.Penalty=options.penalty;
            obj.InteriorPenalty=options.interiorPenalty;obj.MaxBytes=options.maxBytes;
            obj.QuadratureDegree=options.quadratureDegree;
            if isempty(obj.QuadratureDegree),obj.QuadratureDegree=2*space.Element.EmbeddedSuperdegree+4;end
            if ~isscalar(obj.QuadratureDegree)||~isreal(obj.QuadratureDegree)||~isfinite(obj.QuadratureDegree)|| ...
                    obj.QuadratureDegree<0||obj.QuadratureDegree~=fix(obj.QuadratureDegree)
                error('mdemat:elliptic:Quadrature','Quadrature degree must be a finite nonnegative integer.');
            end
            D=options.dirichletFacets;N=options.neumannFacets;R=options.robinFacets;
            if obj.BoundaryType=="periodic"
                if ~isempty(N)||~isempty(R),error('mdemat:elliptic:BoundaryPartition','Periodic problems have no natural boundary data.');end
                D=[];
            end
            validateFacets(space,D,N,R);
            obj.DirichletFacets=D;obj.NeumannFacets=N;obj.RobinFacets=R;
            if obj.InteriorPenalty>0&&space.Element.Degree==0
                error('mdemat:elliptic:PenaltyConsistency','An h-inverse interior jump penalty requires polynomial degree at least one.');
            end
            obj.FluxDirection=mdemat.custom.dg.chooseFluxDirection(space.Mesh);
        end
        function identity=algorithmIdentity(obj)
            identity=struct('Class',class(obj),'Version',1,'Parameters',obj.algorithmParameters());
        end
        function reset(obj)
            obj.assertIdle();obj.Cache=struct();
        end
        function [A,M,info]=assembleSystem(obj)
            guard=obj.beginAssembly(); %#ok<NASGU>
            obj.prepare();A=obj.Cache.Operator;M=obj.Cache.Mass;
            info=struct('Method',class(obj),'Dimensions',obj.Space.NDims, ...
                'Dofs',obj.Space.NGlobalDofs,'MatrixNonzeros',nnz(A),'BoundaryType',obj.BoundaryType, ...
                'GradientConvention','weak alternating gradient','FluxConvention','physical L2 projection of K*q', ...
                'SelfAdjoint',norm(A-A','fro')<=256*eps*max(1,norm(A,'fro')), ...
                'TraceNumericByteBound',obj.Cache.TraceNumericByteBound, ...
                'BudgetScope','Transient cell/COO and numeric trace plans; retained sparse operators and native sparse work are separate');
        end
        function b=assembleLoad(obj,source,options)
            arguments
                obj
                source
                options.dirichlet = 0
                options.neumann = 0
                options.robin = 0
                options.nFields = []
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            obj.prepare();identity=obj.currentIdentity();
            b=obj.assembleSource(source);
            if ~isempty(options.nFields)
                nf=options.nFields;
                if ~isnumeric(nf)||~isscalar(nf)||~isreal(nf)||~isfinite(nf)||nf<1||nf~=fix(nf)
                    error('mdemat:elliptic:FieldCount','nFields must be a positive integer.');
                end
                if size(b,2)==1&&nf>1,b=repmat(b,1,nf);end
                if size(b,2)~=nf,error('mdemat:elliptic:FieldCount','Source field count differs from nFields.');end
            end
            if 16*obj.Space.NGlobalDofs*size(b,2)*(obj.Space.NDims+3)>obj.MaxBytes,error('mdemat:elliptic:MemoryBudget','Source and gradient-lift fields exceed maxBytes.');end
            [lift,penalty]=obj.boundaryLift(options.dirichlet,size(b,2));b=b+penalty;
            for i=1:obj.Space.NDims
                for j=1:obj.Space.NDims,b=b-obj.Cache.Gradient{i}'*(obj.Cache.TensorMass{i,j}*lift{j});end
                b=b-obj.Cache.DriftMass{i}*lift{i};
            end
            b=b+obj.naturalLoad(obj.NeumannFacets,options.neumann,size(b,2));
            b=b+obj.naturalLoad(obj.RobinFacets,options.robin,size(b,2));
            obj.validateIdentity(identity);
            if any(~isfinite(b),'all'),error('mdemat:elliptic:Load','The physical LDG load must remain finite.');end
        end
        function [q,flux]=recoverFlux(obj,U,options)
            arguments
                obj
                U {mustBeNumeric,mustBeFinite}
                options.dirichlet = 0
            end
            guard=obj.beginAssembly(); %#ok<NASGU>
            obj.prepare();identity=obj.currentIdentity();ng=obj.Space.NGlobalDofs;d=obj.Space.NDims;
            if ~ismatrix(U)||size(U,1)~=ng,error('mdemat:elliptic:Shape','Solution rows must match the physical DG space.');end
            [lift,~]=obj.boundaryLift(options.dirichlet,size(U,2));
            values=cell(1,d);for j=1:d,values{j}=obj.Cache.Gradient{j}*U+lift{j};end
            q=zeros(ng,d,size(U,2),'like',U);flux=q;
            for i=1:d
                z=zeros(size(U),'like',U);
                for j=1:d,z=z+obj.Cache.TensorMass{i,j}*values{j};end
                q(:,i,:)=reshape(values{i},ng,1,[]);
                flux(:,i,:)=reshape(obj.Cache.Mass\z,ng,1,[]);
            end
            obj.validateIdentity(identity);
            if any(~isfinite(q),'all')||any(~isfinite(flux),'all'),error('mdemat:elliptic:Flux','Recovered LDG gradient and flux must be finite.');end
        end
    end
    methods (Access=protected)
        function value=algorithmParameters(obj)
            value=struct('BoundaryType',obj.BoundaryType,'DirichletFacets',obj.DirichletFacets, ...
                'NeumannFacets',obj.NeumannFacets,'RobinFacets',obj.RobinFacets, ...
                'Penalty',obj.Penalty,'InteriorPenalty',obj.InteriorPenalty,'QuadratureDegree',obj.QuadratureDegree);
        end
        function result=buildOperators(obj)
            s=obj.Space;d=s.NDims;nl=s.NLocalDofs;ng=s.NGlobalDofs;ne=s.NMeshElements;
            [xi,w]=mdemat.common.fem.referenceRule(s.Element.CellType,obj.QuadratureDegree);
            localBytes=64*nl^2*(d*d+2*d+3)+32*nl*(d+1)*numel(w);
            if localBytes+1024>obj.MaxBytes,error('mdemat:elliptic:MemoryBudget','One physical LDG cell exceeds maxBytes.');end
            % Reserve numeric boundary trace storage as well as transient COO.
            % Final retained sparse matrices/native sparse work are separate.
            planBytes=numel(obj.DirichletFacets)*(16*(d+1)*nl*numel(w)+8*d*numel(w)+8*nl);
            if localBytes+planBytes+1024>obj.MaxBytes,error('mdemat:elliptic:MemoryBudget','Boundary trace plans exceed maxBytes.');end
            count=d*d+2*d+3;budget=(obj.MaxBytes-localBytes-planBytes)/count;
            buffers=cell(1,count);for k=1:count,buffers{k}=mdemat.common.fem.internal.cooBuffer(ng,ng,budget,ne*nl^2);end
            h0=1;g0=2;t0=2+d*d;v0=t0+d;p0=v0+d;r0=p0+1;
            plans=cell(1,0);partners=mdemat.custom.dg.internal.recipePeriodicPartners(s,obj.BoundaryType);
            for e=1:ne
                geom=s.cellGeometry(e);ids=s.dofIndices(e);
                table=obj.tabulateCell(xi,e,1);V=reshape(table.Values,nl,[]);W=w*abs(geom.Determinant);
                X=geom.Origin+geom.Jacobian*xi;K=obj.diffusionValues(X,e);C=obj.scalarValues(obj.Reaction,X,e,'reaction');
                drift=obj.driftValues(X,e);M=(conj(V).*W)*V.';factor=obj.factorMass(M);
                put(h0,ids,ids,M);put(r0,ids,ids,(conj(V).*(W.*C))*V.');
                for i=1:d
                    raw=-(conj(reshape(table.Gradients(:,1,i,:),nl,[])).*W)*V.';
                    put(v0+i-1,ids,ids,obj.solveMass(factor,raw));
                    put(t0+i-1,ids,ids,(conj(V).*(W.*drift(i,:)))*V.');
                    for j=1:d,put(g0+(i-1)*d+j-1,ids,ids,(conj(V).*(W.*reshape(K(i,j,:),1,[])))*V.');end
                end
                for lf=1:numel(geom.Entities{d})
                    face=obj.facetData(geom,lf,partners);F=face.Values;FW=face.Weights;n=face.Normal;
                    raw=conj(F).*FW;
                    if face.Neighbor>0
                        if dot(obj.FluxDirection,n)>=0,columns=ids;trial=F;else,columns=s.dofIndices(face.Neighbor);trial=face.OtherValues;end
                        for j=1:d,put(v0+j-1,ids,columns,obj.solveMass(factor,(raw*n(j))*trial.'));end
                        if obj.InteriorPenalty>0
                            Kf=obj.diffusionValues(face.Coordinates,e);
                            Ko=obj.diffusionValues(face.OtherCoordinates,face.Neighbor);
                            otherGeometry=s.cellGeometry(face.Neighbor);
                            ratio=max(face.Ratio,1/norm(otherGeometry.Jacobian.'*n));
                            % Both owners of a facet must use the same tau.
                            tau=obj.InteriorPenalty*(s.Element.Degree+1)^2*ratio*max(normalCoefficient(Kf,n),normalCoefficient(Ko,n));
                            put(p0,ids,ids,(raw.*tau)*F.');put(p0,ids,s.dofIndices(face.Neighbor),-(raw.*tau)*face.OtherValues.');
                        end
                    elseif ismember(face.FacetId,obj.DirichletFacets)
                        Kf=obj.diffusionValues(face.Coordinates,e);
                        tau=obj.Penalty*(s.Element.Degree+1)^2*face.Ratio*normalCoefficient(Kf,n);
                        put(p0,ids,ids,(raw.*tau)*F.');
                        lift=cell(1,d);for j=1:d,lift{j}=obj.solveMass(factor,raw*n(j));end
                        plans{end+1}=struct('Ids',ids,'Coordinates',face.Coordinates,'Lift',{lift},'Penalty',raw.*tau); %#ok<AGROW>
                    else
                        for j=1:d,put(v0+j-1,ids,ids,obj.solveMass(factor,(raw*n(j))*F.'));end
                        if ismember(face.FacetId,obj.RobinFacets)
                            alpha=obj.scalarValues(obj.RobinCoefficient,face.Coordinates,e,'Robin coefficient');
                            put(p0,ids,ids,(raw.*alpha)*F.');
                        end
                    end
                end
            end
            matrices=cell(size(buffers));for k=1:count,matrices{k}=mdemat.common.fem.internal.cooFinish(buffers{k});end
            B=matrices(v0:v0+d-1);H=cell(d);T=matrices(t0:t0+d-1);
            for i=1:d,for j=1:d,H{i,j}=matrices{g0+(i-1)*d+j-1};end;end
            A=obj.condense(B,H,T,matrices{r0}+matrices{p0});
            result=struct('Mass',matrices{h0},'Gradient',{B},'TensorMass',{H},'DriftMass',{T}, ...
                'Operator',A,'BoundaryPlans',{plans},'TraceNumericByteBound',planBytes);
            function put(k,rows,columns,local)
                if nnz(local)==0,return;end
                b=buffers{k};buffers{k}=[];b=mdemat.common.fem.internal.cooAppend(b,rows,columns,local);buffers{k}=b;
            end
        end
        function A=condense(~,B,H,T,R)
            A=R;
            for i=1:numel(B)
                for j=1:numel(B),A=A+B{i}'*H{i,j}*B{j};end
                A=A+T{i}*B{i};
            end
        end
        function table=tabulateCell(obj,xi,e,order)
            table=mdemat.common.fem.cellTabulation(obj.Space,xi,elements=e,derivativeOrder=order);
        end
        function face=facetData(obj,geometry,lf,partners)
            face=mdemat.custom.dg.internal.recipeFace(obj.Space,geometry,lf,obj.QuadratureDegree,partners);
        end
        function factor=factorMass(~,M)
            [factor,flag]=chol((M+M')/2);
            if flag~=0,error('mdemat:elliptic:MassRank','Physical DG cell mass must be positive definite.');end
        end
        function z=solveMass(~,R,b),z=R\(R'\b);end
        function K=diffusionValues(obj,X,e)
            K=mdemat.common.fem.internal.coefficientValues(obj.Coefficient,X,obj.Space.NDims,e,[obj.Space.NDims,obj.Space.NDims]);
            if ~isreal(K),error('mdemat:elliptic:Diffusivity','Diffusion tensors must be real.');end
            for k=1:size(K,3)
                sample=K(:,:,k);scale=max(abs(sample),[],'all');
                if scale==0,error('mdemat:elliptic:Diffusivity','The sampled diffusion tensor must be positive definite.');end
                sample=sample/scale;[~,flag]=chol(sample/2+sample.'/2);
                if flag~=0,error('mdemat:elliptic:Diffusivity','The sampled symmetric diffusion tensor part must be positive definite.');end
            end
        end
        function c=scalarValues(~,field,X,e,label)
            z=mdemat.common.fem.internal.coefficientValues(field,X,1,e);c=reshape(z,1,[]);
            if ~isreal(c)||any(c<0),error('mdemat:elliptic:Coefficient','Sampled %s must be nonnegative real.',label);end
        end
        function b=driftValues(obj,X,e)
            b=driftSamples(obj.Drift,X,obj.Space.NDims,e);
        end
        function b=assembleSource(obj,source)
            b=mdemat.common.fem.assembleLoad(obj.Space,source,quadratureDegree=obj.QuadratureDegree);
        end
    end
    methods (Access=private)
        function prepare(obj)
            identity=obj.currentIdentity();
            if isfield(obj.Cache,'Identity')&&isequaln(obj.Cache.Identity,identity),return;end
            candidate=obj.buildOperators();obj.validateIdentity(identity);
            if ~isequal(size(candidate.Operator),[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs])|| ...
                    any(~isfinite(nonzeros(candidate.Operator)))||any(~isfinite(nonzeros(candidate.Mass)))
                error('mdemat:elliptic:Assembly','The weighted LDG candidate must be finite and dimensionally consistent.');
            end
            candidate.Identity=identity;obj.Cache=candidate;
        end
        function identity=currentIdentity(obj)
            identity=struct('Space',obj.Space.Identity,'Element',obj.Space.Element.algorithmIdentity(),'Algorithm',obj.algorithmIdentity());
        end
        function validateIdentity(obj,identity)
            if ~isequaln(identity,obj.currentIdentity()),error('mdemat:elliptic:AssemblyChanged','Spatial mathematics changed during weighted LDG assembly.');end
        end
        function [lift,penalty]=boundaryLift(obj,data,nf)
            d=obj.Space.NDims;ng=obj.Space.NGlobalDofs;lift=repmat({zeros(ng,nf)},1,d);penalty=zeros(ng,nf);
            if nf==0,return;end
            for k=1:numel(obj.Cache.BoundaryPlans)
                p=obj.Cache.BoundaryPlans{k};samples=mdemat.common.fem.internal.sourceValues(data,p.Coordinates,1);
                values=reshape(samples,size(p.Coordinates,2),[]);
                if size(values,2)==1&&nf>1,values=repmat(values,1,nf);end
                if size(values,2)~=nf,error('mdemat:elliptic:BoundaryShape','Boundary and solution/source field counts differ.');end
                for j=1:d,lift{j}(p.Ids,:)=lift{j}(p.Ids,:)+p.Lift{j}*values;end
                penalty(p.Ids,:)=penalty(p.Ids,:)+p.Penalty*values;
            end
        end
        function b=naturalLoad(obj,facets,data,nf)
            if isempty(facets)||nf==0,b=zeros(obj.Space.NGlobalDofs,nf);return;end
            b=mdemat.common.fem.assembleBoundaryLoad(obj.Space,data,facets=facets,quadratureDegree=obj.QuadratureDegree);
            if size(b,2)==1&&nf>1,b=repmat(b,1,nf);end
            if size(b,2)~=nf,error('mdemat:elliptic:BoundaryShape','Natural boundary field count differs from source.');end
        end
        function guard=beginAssembly(obj)
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endAssembly());
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:elliptic:Busy','A weighted LDG assembly cannot be reentered or reset.');end
        end
        function endAssembly(obj),obj.Running=false;end
    end
end

function validateFacets(space,varargin)
all=[];
for k=1:numel(varargin)
    ids=varargin{k};
    if any(~isfinite(ids)|ids~=fix(ids)|ids<1|ids>numel(space.Topology.Facets.IsBoundary))|| ...
            any(~space.Topology.Facets.IsBoundary(ids))||numel(unique(ids))~=numel(ids)
        error('mdemat:elliptic:BoundaryFacet','Boundary sets require distinct exterior facet IDs.');
    end
    all=[all,ids]; %#ok<AGROW>
end
if numel(unique(all))~=numel(all),error('mdemat:elliptic:BoundaryOverlap','Dirichlet, Neumann and Robin sets must not overlap.');end
end
function b=driftSamples(value,X,d,e)
nq=size(X,2);
sampled=isa(value,'function_handle');
if sampled
    b=value(X);
elseif isstruct(value)
    if ~isscalar(value)||~all(isfield(value,{'Layout','ElementIds','Values'}))||~isequal(string(value.Layout),"cell"),error('mdemat:elliptic:Drift','Expected an explicit vector cell record.');end
    ids=value.ElementIds;
    if ~isnumeric(ids)||~isreal(ids)||~isvector(ids)||any(~isfinite(ids)|ids<1|ids~=fix(ids))||numel(unique(ids))~=numel(ids)||numel(value.Values)~=d*numel(ids),error('mdemat:elliptic:Drift','Invalid vector cell coefficient record.');end
    ix=find(ids==e);if numel(ix)~=1,error('mdemat:elliptic:Drift','Drift cell record misses an element.');end
    z=reshape(value.Values,d,[]);b=z(:,ix);
else
    b=value;
end
if isnumeric(b)&&isscalar(b)&&b==0
    b=zeros(d,nq);
elseif isnumeric(b)&&numel(b)==d&&isvector(b)&&(~sampled||isequal(size(b),[d,1]))
    b=repmat(reshape(b,d,1),1,nq);
elseif isnumeric(b)&&isequal(size(b),[d,nq])
    b=reshape(b,d,nq);
else
    error('mdemat:elliptic:Drift','Drift must be zero, a d-vector or d-by-nq physical samples.');
end
if ~isreal(b)||any(~isfinite(b),'all'),error('mdemat:elliptic:Drift','Drift samples must be finite real values.');end
end
function values=normalCoefficient(K,n)
values=zeros(1,size(K,3));for q=1:size(K,3),values(q)=n.'*K(:,:,q)*n;end
end
