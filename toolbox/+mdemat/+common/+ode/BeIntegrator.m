classdef BeIntegrator < mdemat.common.ode.DirkIntegrator
    %BEINTEGRATOR Concrete ordinary Be numerical method.
    methods
        function obj=BeIntegrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("be"));
        end
    end
end
