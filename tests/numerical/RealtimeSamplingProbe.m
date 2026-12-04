classdef RealtimeSamplingProbe < mdemat.application.hyperbolic.UwdgScheme
    properties (SetAccess=private)
        SampleCount=0
    end
    methods
        function obj=RealtimeSamplingProbe()
            obj@mdemat.application.hyperbolic.UwdgScheme(config=struct('advection',0, ...
                'ic',@(x)ones(1,size(x,2)),'dt',.01,'cfl',[],'tFinal',.1));
            obj.completeConstruction('RealtimeSamplingProbe');
        end
        function fields=samplePlotFields(obj,state,plan)
            obj.SampleCount=obj.SampleCount+1;
            fields=samplePlotFields@mdemat.application.hyperbolic.UwdgScheme(obj,state,plan);
        end
    end
end
