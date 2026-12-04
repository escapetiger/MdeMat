classdef HeunIntegrator < mdemat.common.ode.ExrkIntegrator
    %HEUNINTEGRATOR Concrete ordinary Heun numerical method.
    methods
        function obj=HeunIntegrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("heun"));
        end
    end
end
