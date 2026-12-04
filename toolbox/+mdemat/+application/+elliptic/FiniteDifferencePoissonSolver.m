classdef FiniteDifferencePoissonSolver < mdemat.application.FiniteDifferenceSolver
    %FINITEDIFFERENCEPOISSONSOLVER Concrete nodal difference PDE method with actual numerical stages.
    % See the original solveFiniteDifference* convenience API for field layout,
    % boundary and equation conventions. All caches belong to the actual method.
    methods
        function obj=FiniteDifferencePoissonSolver(grid,varargin)
            obj@mdemat.application.FiniteDifferenceSolver(grid,varargin{:});
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,forcing,boundaries,options)
            arguments
                obj
                forcing (:,:) double {mustBeFinite}
                boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
                options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
                options.location (1,:) string = "node"
                options.periodic (1,:) logical = false
                options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
                options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.axisClosures (1,:) cell = {}
                options.boundaryData (1,:) cell = {}
                options.faceMasks (1,:) cell = {}
                options.leftNullspace (:,:) double {mustBeFinite} = zeros(0,0)
                options.rightNullspace (:,:) double {mustBeFinite} = zeros(0,0)
                options.gauge (:,:) double {mustBeFinite} = zeros(0,0)
                options.gaugeValues (:,:) double {mustBeFinite} = zeros(0,0)
                options.residualTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-9
                options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
                options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj.beginSolve();guard=onCleanup(@()obj.endSolve()); %#ok<NASGU>
            try
                [solution,report]=obj.solveProblem(obj.Grid,forcing,boundaries,options);
                [solution,report]=obj.publish(solution,report);
            catch failure
                obj.failSolve(failure);rethrow(failure);
            end
        end
    end
    methods (Access=protected)
        function [solution,report]=solveProblem(obj,grid,forcing,boundaries,options)
            d=grid.NDims;operator=obj.prepareSpatial(options);plan=operator.Plan;
            A=obj.assembleDifferentialOperator(operator,options.kappa);
            if size(forcing,1)~=size(A,1),error('mdemat:fdm:Shape','Forcing must have one row per sample.');end
            b=obj.assembleLoad(forcing);
            if ~isempty(options.boundaryData)
                if numel(options.boundaryData)~=d,error('mdemat:fdm:BoundaryLift','boundaryData must contain one entry per axis.');end
                for axis=1:d
                    if ~isempty(plan.AxisExtensions{axis})
                        lift=mdemat.common.fdm.boundaryLift(plan,options.boundaryData{axis},term=axis,maxBytes=options.maxBytes);
                        if ~isequal(size(lift),size(b)),error('mdemat:fdm:Shape','Boundary field count differs from forcing.');end
                        b=b+options.kappa*lift;
                    end
                end
            elseif any(~cellfun(@isempty,plan.AxisExtensions))
                error('mdemat:fdm:BoundaryLift','Ghost extensions require explicit boundaryData, including homogeneous values.');
            end
            constraints=obj.assembleBoundary(plan,boundaries,options.faceMasks,options.maxBytes);
            if isempty(boundaries),constraints.Values=zeros(0,size(b,2));constraints.FixedValues=zeros(0,size(b,2));end
            method="replaceRows";if all(constraints.IsDirichlet),method="eliminate";end
            [A,b,recovery]=obj.reduceBoundary(A,b,constraints,method=method, ...
                leftNullspace=options.leftNullspace,rightNullspace=options.rightNullspace,gauge=options.gauge, ...
                compatibilityTolerance=options.residualTolerance,maxBytes=options.maxBytes);
            G=options.gauge;
            if isempty(G) && ~isempty(A) && norm(A*ones(size(A,2),1),Inf)<= ...
                    options.residualTolerance*max(1,norm(A,Inf))
                error('mdemat:fdm:GaugeRequired','A constant null mode requires explicit left/right bases and a gauge.');
            end
            physicalA=A;physicalB=b;
            if ~isempty(G)
                r=size(G,1);c=options.gaugeValues;
                if ~isequal(size(c),[r,size(b,2)]),error('mdemat:fdm:Gauge','gaugeValues must have one row per gauge and one column per field.');end
                A=[A,sparse(options.leftNullspace);sparse(G),sparse(r,r)];b=[b;c];
            end
            if isempty(A)
                reduced=zeros(0,size(b,2));stats=struct('converged',true,'relativeResidual',0);
            else
                solver=obj.createLinearSolver(options.residualTolerance);
                [reduced,stats]=solver.solve(A=A,b=b);
                if ~stats.converged,error('mdemat:fdm:LinearSolve','Poisson solve did not satisfy its true residual tolerance.');end
            end
            reduced=reduced(1:numel(recovery.FreeIndices),:);
            values=obj.recoverFields(reduced,recovery,constraints,size(forcing,2));
            residual=physicalA*reduced-physicalB;
            solution=struct('Grid',grid,'Location',plan.Location,'Periodic',plan.Periodic,'Values',values);
            report=struct('Converged',stats.converged,'ResidualNorm',norm(residual,'fro'), ...
                'RelativeResidual',norm(residual,'fro')/max(1,norm(physicalB,'fro')), ...
                'BoundaryResidualNorm',norm(constraints.Matrix*values-constraints.Values,'fro'), ...
                'LinearSolve',stats,'BoundaryMethod',method);
        end
        function value=assembleLoad(~,forcing),value=forcing;end
        function solver=createLinearSolver(~,tolerance)
            solver=mdemat.common.linalg.DirectSolver(tol=tolerance,preconditioner="none");
        end
    end
end
