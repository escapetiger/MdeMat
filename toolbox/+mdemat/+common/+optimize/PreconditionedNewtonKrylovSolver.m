classdef PreconditionedNewtonKrylovSolver < mdemat.common.optimize.NewtonKrylovSolver
    %PRECONDITIONEDNEWTONKRYLOVSOLVER Declared inverse sides/setup/update.
    % Setup context captures the physical point/J by value; inverse actions
    % live in the L*J*R working coordinates. Left is fixed within each linear
    % solve; variable right requires the actual FlexibleGmresSolver.
    properties (SetAccess=private)
        SetupCount (1,1) double=0
    end
    properties (Access=private)
        SetupState=[]
    end
    methods
        function obj=PreconditionedNewtonKrylovSolver(varargin),obj@mdemat.common.optimize.NewtonKrylovSolver(varargin{:});end
    end
    methods (Access=protected)
        function candidate=createCopy(obj)
            controls=obj.Options;linear=obj.linearConfiguration();
            if ~isempty(linear),controls.linearSolver=linear;end
            candidate=mdemat.common.optimize.PreconditionedNewtonKrylovSolver(controls);
        end
        function resetMethodState(obj)
            obj.SetupCount=0;obj.SetupState=[];
        end
        function [prepared,state]=setupPreconditioner(obj,context,~,setup)
            [prepared,state]=setup(context,obj.SetupState);
            obj.SetupState=state;obj.SetupCount=obj.SetupCount+1;
        end
        function name=algorithmName(~),name="preconditionedNewtonKrylov";end
    end
end
