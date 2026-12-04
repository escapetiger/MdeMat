classdef InvalidDerivativeProbe < mdemat.common.fdm.DerivativeOperator
    properties
        FailPreparation = true
        FailMatrix = true
    end
    methods
        function obj=InvalidDerivativeProbe(grid)
            obj@mdemat.common.fdm.DerivativeOperator(grid,2);
        end
    end
    methods (Access=protected)
        function plan=preparePlan(obj,grid,orders,settings)
            plan=preparePlan@mdemat.common.fdm.FiniteDifferenceOperator(obj,grid,orders,settings);
            if obj.FailPreparation,plan.Orders=1;end
        end
        function value=assembleTerm(obj,plan,term)
            value=assembleTerm@mdemat.common.fdm.FiniteDifferenceOperator(obj,plan,term);
            if obj.FailMatrix,value(1,1)=NaN;end
        end
    end
end
