classdef TestExecutionProcessFinalizeProbe < mdemat.application.hyperbolic.UwdgScheme
    % Test owner whose numerical reconstruction must run without graphics.
    properties
        CompletionCount = 0
    end
    methods
        function obj=TestExecutionProcessFinalizeProbe()
            obj@mdemat.application.hyperbolic.UwdgScheme(config=struct( ...
                'advection',0,'ic',@(x)ones(1,size(x,2)), ...
                'dt',.1,'cfl',[],'tFinal',.1));
            obj.completeConstruction('TestExecutionProcessFinalizeProbe');
        end
        function state=finalize(obj,state)
            obj.CompletionCount=obj.CompletionCount+1;
            state.Dofs.U=state.Dofs.U+1;
        end
    end
end
