classdef ShiftedRk4Probe < mdemat.common.ode.Exrk4Integrator
    properties (SetAccess=private)
        Calls = []
        Perturbation
        FailStage
    end
    methods
        function obj=ShiftedRk4Probe(epsilon,failStage)
            if nargin<1,epsilon=.5;end
            if nargin<2,failStage=0;end
            obj@mdemat.common.ode.Exrk4Integrator();obj.Perturbation=epsilon;obj.FailStage=failStage;obj.Definition.Order=2;
        end
    end
    methods (Access=protected)
        function Y=stageState(obj,i,u,h,k)
            obj.Calls(end+1)=i;
            if i==obj.FailStage,error('mdemat:test:AdjustedStage','Deliberate stage failure.');end
            Y=stageState@mdemat.common.ode.ExrkIntegrator(obj,i,u,h,k);
            if i==2,Y=Y+obj.Perturbation*h^2;end
        end
        function value=algorithmParameters(obj)
            value=struct('Perturbation',obj.Perturbation,'FailStage',obj.FailStage);
        end
    end
end
