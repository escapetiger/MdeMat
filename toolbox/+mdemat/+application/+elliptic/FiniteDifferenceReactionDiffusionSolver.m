classdef FiniteDifferenceReactionDiffusionSolver < mdemat.application.FiniteDifferenceSolver
    %FINITEDIFFERENCEREACTIONDIFFUSIONSOLVER Concrete nodal difference PDE method with actual numerical stages.
    % See the original solveFiniteDifference* convenience API for field layout,
    % boundary and equation conventions. All caches belong to the actual method.
    methods
        function obj=FiniteDifferenceReactionDiffusionSolver(grid,varargin)
            obj@mdemat.application.FiniteDifferenceSolver(grid,varargin{:});
        end
    end
    methods (Sealed)
        function [solution,report]=solve(obj,forcing,reaction,reactionDerivative,boundaries,options)
            arguments
                obj
                forcing (:,1) double {mustBeFinite}
                reaction (1,1) function_handle
                reactionDerivative (1,1) function_handle
                boundaries (1,:) struct = struct('Axis',{},'Side',{},'Alpha',{},'Beta',{},'Values',{})
                options.kappa (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
                options.initial (:,1) double {mustBeFinite} = zeros(size(forcing))
                options.periodic (1,:) logical = false
                options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
                options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.fTol (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
                options.maxIter (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 40
                options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
                options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj.beginSolve();guard=onCleanup(@()obj.endSolve()); %#ok<NASGU>
            try
                [solution,report]=obj.solveProblem(obj.Grid,forcing,reaction,reactionDerivative,boundaries,options);
                [solution,report]=obj.publish(solution,report);
            catch failure
                obj.failSolve(failure);rethrow(failure);
            end
        end
    end
    methods (Access=protected)
        function [solution,report]=solveProblem(obj,grid,forcing,reaction,reactionDerivative,boundaries,options)
            operator=obj.prepareSpatial(options);plan=operator.Plan;
            A=obj.assembleDifferentialOperator(operator,options.kappa);
            n=size(A,1);
            if size(forcing,1)~=n||size(options.initial,1)~=n,error('mdemat:fdm:Shape','Forcing/initial must have one entry per Grid sample.');end
            constraints=obj.assembleBoundary(plan,boundaries,{},options.maxBytes);
            method="replaceRows";if all(constraints.IsDirichlet),method="eliminate";end
            [A,b,recovery]=obj.reduceBoundary(A,forcing,constraints,method=method,maxBytes=options.maxBytes);
            free=recovery.FreeIndices;boundaryRows=constraints.RowIds;
            F=@residual;J=@jacobian;
            if isempty(free)
                values=zeros(0,1);stats=struct('converged',true,'terminationReason','fullyPrescribed');
            else
                solver=obj.createNonlinearSolver(J,options.fTol,options.maxIter);
                [values,stats]=solver.solve(F,options.initial(free));
            end
            fullValues=restore(values);r=zeros(0,1);if ~isempty(free),r=F(values);end
            solution=struct('Grid',grid,'Location',plan.Location,'Periodic',plan.Periodic,'Values',fullValues);
            report=struct('Converged',stats.converged,'ResidualNorm',norm(r), ...
                'BoundaryResidualNorm',norm(constraints.Matrix*fullValues-constraints.Values), ...
                'TerminationReason',stats.terminationReason,'NonlinearSolve',stats);
                function full=restore(z)
                    full=obj.recoverFields(z,recovery,constraints,1);
                end
                function r=residual(z)
                    nonlinear=obj.reactionValue(reaction,restore(z));
                    if ~isa(nonlinear,'double')||~isequal(size(nonlinear),[n,1])||any(~isfinite(nonlinear))
                        error('mdemat:fdm:Reaction','Reaction must return a finite double N-by-1 field.');
                    end
                    if method=="replaceRows",nonlinear(boundaryRows)=0;end
                    r=A*z+nonlinear(free)-b;
                end
                function jac=jacobian(z)
                    derivative=obj.reactionJacobian(reactionDerivative,restore(z));
                    if ~isa(derivative,'double')||~allfinite(derivative)
                        error('mdemat:fdm:ReactionJacobian','Reaction derivative must be finite double.');
                    end
                    if isvector(derivative)&&numel(derivative)==n,derivative=spdiags(derivative(:),0,n,n);end
                    if ~isequal(size(derivative),[n,n]),error('mdemat:fdm:ReactionJacobian','Reaction derivative must be N-vector or N-by-N Jacobian.');end
                    if method=="replaceRows",derivative(boundaryRows,:)=0;end
                    jac=A+derivative(free,free);
                end
        end
        function solver=createNonlinearSolver(~,jacobian,tolerance,iterations)
            solver=mdemat.common.optimize.NewtonSolver(jacFun=jacobian,fTol=tolerance, ...
                maxIter=iterations,lineSearch="backtracking");
        end
        function value=reactionValue(~,reaction,field),value=reaction(field);end
        function value=reactionJacobian(~,derivative,field),value=derivative(field);end
    end
end
