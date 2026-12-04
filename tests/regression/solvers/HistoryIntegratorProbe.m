classdef HistoryIntegratorProbe < mdemat.common.dae.structured.ConstrainedIntegrator
    %HISTORYINTEGRATORPROBE Concrete two-stage/two-history observation fixture.
    methods
        function obj = HistoryIntegratorProbe()
            obj@mdemat.common.dae.structured.ConstrainedIntegrator(2, 2, 1);
        end
        function setClock(obj, now, next, count)
            % Fixture-only access to the protected observation time contract.
            obj.Time.Now = now;
            obj.Time.Next = next;
            obj.Time.Count = count;
        end
        function setHistory(obj,history)
            obj.U0=history;
        end
    end
    methods (Access=protected)
        function value = computeStep(obj, varargin)
            value = obj.U0{1, 1};
        end
    end
end
