classdef KslFailureProbe < mdemat.common.lowrank.KslIntegrator
    methods (Access=protected)
        function value=advanceS(~,~,~,~,~) %#ok<STOUT>
            error('mdemat:test:KslStageFailure','Controlled failure before accepted commit.');
        end
    end
end
