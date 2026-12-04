classdef BiharmonicSolver < handle
    %BIHARMONICSOLVER Concrete variational method with actual mathematical phases.
    %   Constructor data stays fixed for the cache lifetime. Source/boundary
    %   data belongs to each solve; reset before changing external geometry.
    properties (SetAccess=private)
        Space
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
        function obj=BiharmonicSolver(space,options)
            arguments
                space (1,1) mdemat.common.fem.Space
                options.coefficient = 1
                options.quadratureDegree = []
                options.tolerance (1,1) double {mustBePositive,mustBeFinite} = 1e-10
                options.linearSolver = []
            end
            obj.Space=space;obj.Options=options;
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,source,options)
            arguments
                obj
                source
                options.facets (1,:) double = find(obj.Space.Topology.Facets.IsBoundary).'
                options.value = 0
                options.normalDerivative = []
                options.constraints = []
            end
            obj.assertIdle();obj.Running=true;guard=onCleanup(@()obj.endRun());
            obj.Solution=struct();obj.Report=struct();obj.Status="RUNNING";
            operationIdentity=[];
            try
                operationIdentity=obj.currentSpatialIdentity();
                if ~isempty(obj.PreparedSpatialIdentity)&&~isequaln(obj.PreparedSpatialIdentity,operationIdentity)
                    obj.clearSpatialCache();
                end
                space=obj.Space;
                options.coefficient=obj.Options.coefficient;
                options.quadratureDegree=obj.Options.quadratureDegree;
                options.tolerance=obj.Options.tolerance;
                if isempty(obj.LinearMethod),obj.LinearMethod=obj.createLinearSolver();end
                if ~ismember(space.Conformity,["H2","nonconformingH2"]),error('mdemat:elliptic:Conformity','Biharmonic requires an H2 or nonconformingH2 scalar space.');end
                A=obj.prepareMatrix();
                b=obj.assembleLoad(source);
                c=options.constraints;if isempty(c),c=obj.createConstraints(options.facets,options.value,options.normalDerivative);end
                [u,report]=obj.solveSystem(A,b,c);
                mdemat.application.internal.validateCoefficients(u,[space.NGlobalDofs,size(b,2)]);
                solution=struct('Space',space,'Coefficients',u,'U',u,'Constraints',c);

                if ~report.Converged||any(~isfinite(solution.U),'all')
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
        function A=prepareMatrix(obj)
            if ~isfield(obj.Cached,'Matrix')
                identity=obj.currentSpatialIdentity();form=obj.createHessianForm();value=form.assemble();
                mdemat.application.internal.validateCoefficients(value,[obj.Space.NGlobalDofs,obj.Space.NGlobalDofs]);
                obj.assertSpatialIdentity(identity);obj.Cached.Matrix=value;obj.PreparedSpatialIdentity=identity;
            end
            A=obj.Cached.Matrix;
        end
        function form=createHessianForm(obj)
            form=mdemat.common.fem.HessianForm(obj.Space,obj.Space,coefficient=obj.Options.coefficient,quadratureDegree=obj.Options.quadratureDegree);
        end
        function b=assembleLoad(obj,source)
            b=mdemat.common.fem.assembleLoad(obj.Space,source,quadratureDegree=obj.Options.quadratureDegree);
        end
        function c=createConstraints(obj,facets,value,derivative)
            c=mdemat.common.fem.clampedConstraints(obj.Space,facets,value,derivative);
        end
    end
    methods (Access=private)
        function identity=currentSpatialIdentity(obj)
            identity=mdemat.application.internal.spatialIdentity(obj.Space,obj.spatialParameters());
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
