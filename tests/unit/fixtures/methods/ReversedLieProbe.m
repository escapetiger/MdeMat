classdef ReversedLieProbe < mdemat.common.splitting.LieTrotterIntegrator
    properties (SetAccess=private)
        PlanCalls = 0
    end
    methods
        function obj=ReversedLieProbe(factors)
            obj@mdemat.common.splitting.LieTrotterIntegrator(factors=factors);
        end
    end
    methods (Access=protected)
        function [indices,starts,steps]=substeps(obj,time,stepSize)
            [indices,starts,steps]=substeps@mdemat.common.splitting.LieTrotterIntegrator(obj,time,stepSize);
            indices=fliplr(indices);obj.PlanCalls=obj.PlanCalls+1;
        end
    end
end
