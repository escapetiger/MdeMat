classdef NewtonKrylovSolver < mdemat.common.optimize.NewtonSolver
    %NEWTONKRYLOVSOLVER Inexact Newton with explicit J or matrix-free Jv.
    % Outer forcing checks the physical row-scaled J_model*s+F, independently
    % of the native/preconditioned inner stopping criterion.
    methods
        function obj=NewtonKrylovSolver(varargin),obj@mdemat.common.optimize.NewtonSolver(varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj)
            controls=obj.Options;linear=obj.linearConfiguration();
            if ~isempty(linear),controls.linearSolver=linear;end
            candidate=mdemat.common.optimize.NewtonKrylovSolver(controls);
        end
        function name=algorithmName(~),name="newtonKrylov";end
        function value=usesExplicitJacobian(~,options)
            value=options.useMatrix||(~isempty(options.jacFun)&&isempty(options.jvFun))||~isempty(options.jacobian);
        end
        function solver=linearSolverForRun(obj,options,~)
            if isempty(obj.LinearMethod)
                solver=mdemat.common.linalg.createLinearSolver([],method=options.krylov,preconditioner="none");
            else
                solver=obj.LinearMethod;
            end
            if ~isa(solver,'mdemat.common.linalg.KrylovSolver')
                error('mdemat:optimize:LinearMethod','Newton-Krylov requires a concrete Krylov method.');
            end
        end
        function [delta,report]=computeDirection(~,solver,operator,rhs,args)
            patch=struct();for k=1:2:numel(args),patch.(args{k})=args{k+1};end
            if string(patch.method)~=solver.Method
                error('mdemat:optimize:LinearMethod','Configured Krylov identity and concrete method differ.');
            end
            solver.setOptions(patch);
            [delta,report]=solver.solve(A=operator,b=rhs,failOnFailure=false);
        end
    end
end
