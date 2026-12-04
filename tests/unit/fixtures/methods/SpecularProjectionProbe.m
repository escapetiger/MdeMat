classdef SpecularProjectionProbe < mdemat.application.hyperbolic.SemiLagrangianAdvectionSolver
    properties
        ProjectionCalls=0
        RejectInitial=false
    end
    methods
        function obj=SpecularProjectionProbe(space,integrator)
            obj@mdemat.application.hyperbolic.SemiLagrangianAdvectionSolver(space,integrator);
        end
    end
    methods (Access=protected)
        function value=projectSpecularInitial(obj,varargin)
            obj.ProjectionCalls=obj.ProjectionCalls+1;
            value=projectSpecularInitial@mdemat.application.hyperbolic.SemiLagrangianAdvectionSolver(obj,varargin{:});
            if obj.RejectInitial,value=value(1:end-1,:);end
        end
    end
end
