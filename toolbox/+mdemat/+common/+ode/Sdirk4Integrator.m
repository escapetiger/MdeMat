classdef Sdirk4Integrator < mdemat.common.ode.DirkIntegrator
    %SDIRK4INTEGRATOR Concrete ordinary Sdirk4 numerical method.
    methods
        function obj=Sdirk4Integrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("sdirk4"));
        end
    end
end
