classdef StageAdjustedRk4 < mdemat.common.ode.Exrk4Integrator
    %STAGEADJUSTEDRK4 Demonstrate a real second-stage research modification.
    %   Y_2 <- Y_2 + epsilon*h^2. On y'=y this adds
    %   epsilon*(h^3/3+h^4/6+h^5/12) to one RK4 step and gives global order 2.
    %   This pedagogical method has its own identity and order declaration;
    %   inheriting an RK4 implementation does not certify fourth order.
    properties (SetAccess=private)
        Perturbation
        AdjustedStages = 0
    end
    methods
        function obj=StageAdjustedRk4(epsilon)
            arguments
                epsilon (1,1) double {mustBeReal,mustBeFinite} = 1
            end
            obj@mdemat.common.ode.Exrk4Integrator();
            obj.Perturbation=epsilon;obj.Definition.Order=2;
        end
    end
    methods (Access=protected)
        function Y=stageState(obj,index,u,h,slopes)
            Y=stageState@mdemat.common.ode.Exrk4Integrator(obj,index,u,h,slopes);
            if index==2
                Y=Y+obj.Perturbation*h^2;obj.AdjustedStages=obj.AdjustedStages+1;
            end
        end
        function value=algorithmParameters(obj)
            value=algorithmParameters@mdemat.common.ode.Exrk4Integrator(obj);
            value.Perturbation=obj.Perturbation;
        end
    end
end
