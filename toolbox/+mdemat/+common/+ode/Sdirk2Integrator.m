classdef Sdirk2Integrator < mdemat.common.ode.DirkIntegrator
    %SDIRK2INTEGRATOR Concrete ordinary Sdirk2 numerical method.
    methods
        function obj=Sdirk2Integrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("sdirk2"));
        end
    end
end
