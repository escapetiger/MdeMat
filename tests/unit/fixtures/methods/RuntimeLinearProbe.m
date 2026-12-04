classdef RuntimeLinearProbe < mdemat.common.linalg.DirectSolver
    %RUNTIMELINEARPROBE Attempt forbidden lifecycle mutation in real hooks.
    properties
        ReenterCapture = false
        ReenterRestore = false
    end
    methods (Access=protected)
        function workspace=captureMethodWorkspace(obj)
            if obj.ReenterCapture
                obj.ReenterCapture=false;obj.reset();
            end
            workspace=struct();
        end
        function restoreMethodWorkspace(obj,workspace)
            if obj.ReenterRestore
                obj.ReenterRestore=false;obj.reset();
            end
            restoreMethodWorkspace@mdemat.common.linalg.LinearSolver(obj,workspace);
        end
    end
end
