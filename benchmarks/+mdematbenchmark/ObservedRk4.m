classdef ObservedRk4 < mdemat.common.ode.Exrk4Integrator
    %OBSERVEDRK4 Diagnostic-only same-formula stage dispatch benchmark.
    properties (SetAccess=private)
        StageCalls = 0
    end
    methods (Access=protected)
        function value=stageState(obj,index,u,h,slopes)
            obj.StageCalls=obj.StageCalls+1;
            value=stageState@mdemat.common.ode.Exrk4Integrator(obj,index,u,h,slopes);
        end
    end
end
