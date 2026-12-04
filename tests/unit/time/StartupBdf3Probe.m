classdef StartupBdf3Probe < mdemat.common.ode.Bdf3Integrator
    properties (SetAccess=private)
        StarterCount = 0
        LastStarter = []
    end
    methods (Access=protected)
        function value=createStarter(obj)
            value=RecordingSdirk3Probe();obj.LastStarter=value;obj.StarterCount=obj.StarterCount+1;
        end
        function value=algorithmParameters(~),value=struct('Starter','RecordingSdirk3Probe');end
    end
end
