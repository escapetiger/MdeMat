classdef KslExactSProbe < mdemat.common.lowrank.KslIntegrator
    properties (SetAccess=private)
        SCalls = 0
    end
    methods (Access=protected)
        function value=advanceS(obj,~,~,value,stepSize)
            % The probe equation is F'=F; only its negative S flow is exact.
            obj.SCalls=obj.SCalls+1;value=exp(-stepSize)*value;
        end
    end
end
