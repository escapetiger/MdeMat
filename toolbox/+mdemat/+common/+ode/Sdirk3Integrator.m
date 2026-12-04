classdef Sdirk3Integrator < mdemat.common.ode.DirkIntegrator
    %SDIRK3INTEGRATOR Concrete ordinary Sdirk3 numerical method.
    methods
        function obj=Sdirk3Integrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("sdirk3"));
        end
    end
end
