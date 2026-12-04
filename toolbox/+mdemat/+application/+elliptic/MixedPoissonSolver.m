classdef MixedPoissonSolver < handle
    %MIXEDPOISSONSOLVER Concrete variational method with actual mathematical phases.
    %   Constructor data stays fixed for the cache lifetime. Source/boundary
    %   data belongs to each solve; reset before changing external geometry.
    properties (SetAccess=private)
        FluxSpace
        PressureSpace
        Solution = struct()
        Report = struct()
        Status = "UNPREPARED"
    end
    properties (Access=private)
        Options
        Cached = struct()
        LinearMethod = []
        PreparedSpatialIdentity = []
        Running = false
    end
    methods
        function obj=MixedPoissonSolver(fluxSpace,pressureSpace,options)
            arguments
                fluxSpace (1,1) mdemat.common.fem.Space
                pressureSpace (1,1) mdemat.common.fem.Space
                options.kappa = 1
                options.quadratureDegree = []
                options.tolerance (1,1) double {mustBePositive,mustBeFinite} = 1e-10
                options.linearSolver = []
            end
            obj.FluxSpace=fluxSpace;obj.PressureSpace=pressureSpace;obj.Options=options;
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,source,options)
            arguments
                obj
                source
                options.pressureFacets (1,:) double = find(obj.FluxSpace.Topology.Facets.IsBoundary).'
                options.pressure = 0
                options.normalFacets (1,:) double = []
                options.normalFlux = 0
                options.meanPressure = 0
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            operationIdentity=[];
            try
                operationIdentity=obj.currentSpatialIdentity();
                if ~isempty(obj.PreparedSpatialIdentity)&&~isequaln(obj.PreparedSpatialIdentity,operationIdentity)
                    obj.clearSpatialCache();
                end
                fluxSpace=obj.FluxSpace;
                pressureSpace=obj.PressureSpace;
                options.kappa=obj.Options.kappa;
                options.quadratureDegree=obj.Options.quadratureDegree;
                options.tolerance=obj.Options.tolerance;
                if isempty(obj.LinearMethod),obj.LinearMethod=obj.createLinearSolver();end
                if fluxSpace.Conformity~="Hdiv"||pressureSpace.Conformity~="L2"||~isequal(fluxSpace.Mesh,pressureSpace.Mesh)
                    error('mdemat:elliptic:MixedPair','Mixed Poisson needs Hdiv flux and L2 pressure on the same mesh.');
                end
                family=string(fluxSpace.Element.Family);p=fluxSpace.Element.Degree;
                if family=="RaviartThomas",expected=p;elseif family=="BrezziDouglasMarini",expected=p-1;else,error('mdemat:elliptic:MixedPair','Only verified RT/DG and BDM/DG pairs are supported.');end
                if pressureSpace.Element.Degree~=expected,error('mdemat:elliptic:MixedPair','Pressure degree does not match the stable flux pair.');end
                if ~isempty(intersect(options.pressureFacets,options.normalFacets)),error('mdemat:elliptic:BoundaryOverlap','Pressure and normal flux facets overlap.');end
                allBoundary=find(fluxSpace.Topology.Facets.IsBoundary).';
                if ~isequal(sort(unique([options.pressureFacets,options.normalFacets])),sort(allBoundary)),error('mdemat:elliptic:BoundaryPartition','Every exterior facet requires pressure or normal flux data.');end
                d=fluxSpace.NDims;k=options.kappa;if isscalar(k),k=k*eye(d);end
                if ~isnumeric(k)||~isequal(size(k),[d,d])||any(~isfinite(k(:)))||norm(k-k','fro')>1e-12*norm(k,'fro')||any(eig(k)<=0)
                    error('mdemat:elliptic:Diffusivity','kappa must be a uniform Hermitian positive definite tensor.');
                end
                [M,D]=obj.prepareMatrices(k);
                nf=fluxSpace.NGlobalDofs;np=pressureSpace.NGlobalDofs;A=[M,-D';-D,sparse(np,np)];
                bp=obj.assemblePressureLoad(source);
                bf=obj.assemblePressureTrace(options.pressureFacets,options.pressure);
                if size(bf,2)==1&&size(bp,2)>1,bf=repmat(bf,1,size(bp,2));end
                b=[bf;-bp];cf=obj.createNormalConstraints(options.normalFacets,options.normalFlux);
                if size(cf.g0,2)==1&&size(b,2)>1,cf.g0=repmat(cf.g0,1,size(b,2));cf.Values=repmat(cf.Values,1,size(b,2));end
                c=cf;c.NGlobalDofs=nf+np;c.Matrix=[cf.Matrix,sparse(size(cf.Matrix,1),np)];c.P=blkdiag(cf.P,speye(np));c.g0=[cf.g0;zeros(np,size(b,2))];
                G=sparse(0,nf+np);means=zeros(0,size(b,2));groups=mdemat.common.fem.internal.cellComponents(pressureSpace);
                for j=1:numel(groups)
                    cells=groups{j};incident=allBoundary(ismember(fluxSpace.Topology.Facets.Cells(allBoundary,1),cells));
                    if ~isempty(intersect(incident,options.pressureFacets)),continue;end
                    one=mdemat.common.fem.interpolateField(pressureSpace,1,elements=cells);
                    if norm(one'*(D*cf.g0-bp),Inf)>options.tolerance*max(1,norm(bp,'fro'))
                        error('mdemat:elliptic:IncompatibleNormalFlux','Source and prescribed outward flux violate componentwise conservation.');
                    end
                    row=mdemat.common.fem.assembleLoad(pressureSpace,1,elements=cells)';vol=row*one;G(end+1,:)=[sparse(1,nf),row/vol];
                    mean=options.meanPressure;if isscalar(mean),mean=repmat(mean,1,size(b,2));end;if size(mean,1)>1,mean=mean(j,:);end;means(end+1,:)=mean;
                end
                [u,report]=obj.solveSystem(A,b,c,G,means);
                mdemat.application.internal.validateCoefficients(u,[nf+np,size(b,2)]);
                solution=struct('FluxSpace',fluxSpace,'PressureSpace',pressureSpace,'FluxCoefficients',u(1:nf,:), ...
                    'PressureCoefficients',u(nf+1:end,:),'Sigma',u(1:nf,:),'U',u(nf+1:end,:));
                report.ConservationResidualNorm=norm(D*solution.Sigma-bp,'fro');

                if ~report.Converged||any(~isfinite(solution.U),'all')||any(~isfinite(solution.Sigma),'all')
                    error('mdemat:application:InvalidCandidate','The variational candidate failed its physical residual contract.');
                end
                obj.assertSpatialIdentity(operationIdentity);
                report.Algorithm=class(obj);report.LinearMethod=class(obj.LinearMethod);
                obj.Solution=solution;obj.Report=report;obj.Status="COMPLETED";
            catch failure
                obj.discardChangedSpatial(operationIdentity);
                obj.Status="FAILED";obj.Report=struct('Status','FAILED','ErrorIdentifier',failure.identifier,'ErrorMessage',failure.message);rethrow(failure);
            end
            clear guard
            mdemat.common.execution.acceptBoundary(struct('Kind','solved','Time',[], ...
                'Status','COMPLETED','Algorithm',class(obj)),solution,report);
        end
        function reset(obj)
            obj.assertIdle();obj.clearSpatialCache();obj.Solution=struct();obj.Report=struct();obj.Status="UNPREPARED";
        end
    end
    methods (Access=protected)
        function parameters=spatialParameters(~)
            % Mathematical knobs added by a variant; exclude RHS and counters.
            % A change between operations invalidates the local spatial cache.
            parameters=struct();
        end
        function linear=createLinearSolver(obj)
            linear=obj.Options.linearSolver;
            if isempty(linear),linear=mdemat.common.linalg.DirectSolver(tol=obj.Options.tolerance,preconditioner="none");end
            if ~isa(linear,'mdemat.common.linalg.LinearSolver'),error('mdemat:application:LinearMethod','Provide an actual linear method.');end
        end
        function [u,report]=solveSystem(obj,A,b,constraints,varargin)
            gauges=sparse(0,size(A,2));means=zeros(0,size(b,2));
            if ~isempty(varargin),gauges=varargin{1};means=varargin{2};end
            [u,report]=mdemat.common.fem.internal.solveConstrained(A,b,constraints,obj.Options.tolerance,gauges,means,obj.LinearMethod);
        end
        function [M,D]=prepareMatrices(obj,k)
            if ~isfield(obj.Cached,'Mass')
                identity=obj.currentSpatialIdentity();mass=obj.createMassForm(k);divergence=obj.createDivergenceForm();
                M=mass.assemble();D=divergence.assemble();
                mdemat.application.internal.validateCoefficients(M,[obj.FluxSpace.NGlobalDofs,obj.FluxSpace.NGlobalDofs]);
                mdemat.application.internal.validateCoefficients(D,[obj.PressureSpace.NGlobalDofs,obj.FluxSpace.NGlobalDofs]);
                obj.assertSpatialIdentity(identity);obj.Cached=struct('Mass',M,'Divergence',D);obj.PreparedSpatialIdentity=identity;
            else,M=obj.Cached.Mass;D=obj.Cached.Divergence;end
        end
        function form=createMassForm(obj,k)
            form=mdemat.common.fem.MassForm(obj.FluxSpace,obj.FluxSpace,coefficient=k\eye(obj.FluxSpace.NDims),quadratureDegree=obj.Options.quadratureDegree);
        end
        function form=createDivergenceForm(obj)
            form=mdemat.common.fem.DivergenceForm(obj.PressureSpace,obj.FluxSpace,quadratureDegree=obj.Options.quadratureDegree);
        end
        function b=assemblePressureLoad(obj,source)
            b=mdemat.common.fem.assembleLoad(obj.PressureSpace,source,quadratureDegree=obj.Options.quadratureDegree);
        end
        function b=assemblePressureTrace(obj,facets,values)
            b=-mdemat.common.fem.assembleBoundaryLoad(obj.FluxSpace,values,facets=facets,trace="normal",quadratureDegree=obj.Options.quadratureDegree);
        end
        function c=createNormalConstraints(obj,facets,values)
            c=mdemat.common.fem.normalTraceConstraints(obj.FluxSpace,facets,values);
        end
    end
    methods (Access=private)
        function identity=currentSpatialIdentity(obj)
            identity=mdemat.application.internal.spatialIdentity({obj.FluxSpace,obj.PressureSpace},obj.spatialParameters());
        end
        function assertSpatialIdentity(obj,identity)
            if ~isequaln(identity,obj.currentSpatialIdentity())
                error('mdemat:application:SpatialParametersChanged','Spatial mathematics changed during an active operation.');
            end
        end
        function discardChangedSpatial(obj,identity)
            try,same=~isempty(identity)&&isequaln(identity,obj.currentSpatialIdentity());catch,same=false;end
            if ~same,obj.clearSpatialCache();end
        end
        function clearSpatialCache(obj)
            obj.Cached=struct();obj.LinearMethod=[];obj.PreparedSpatialIdentity=[];
        end
        function assertIdle(obj)
            if obj.Running,error('mdemat:application:Busy','An active variational operation cannot be reentered or reset.');end
        end
        function endRun(obj),obj.Running=false;end
    end
end
