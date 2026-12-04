classdef RuntimeBeProbe < mdemat.common.dae.structured.BeIntegrator
    properties
        Reenter = ""
        Cache = 0
    end
    methods
        function obj=RuntimeBeProbe(),obj@mdemat.common.dae.structured.BeIntegrator(.5);end
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(obj)
            if obj.Reenter=="capture",obj.captureWorkspace();end
            workspace=struct('Cache',obj.Cache);
        end
        function restoreMethodWorkspace(obj,workspace)
            obj.requireRuntimeFields(workspace,{'Cache'});
            if obj.Reenter=="restore"
                obj.Reenter="";obj.captureWorkspace();
            end
            obj.Cache=workspace.Cache;
        end
    end
end
