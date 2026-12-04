classdef ImpIntegrator < mdemat.common.ode.DirkIntegrator
    %IMPINTEGRATOR Concrete ordinary Imp numerical method.
    methods
        function obj=ImpIntegrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("imp"));
        end
    end
end
