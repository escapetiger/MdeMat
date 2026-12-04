classdef Sdirk4Integrator < mdemat.common.dae.DirkIntegrator
    %SDIRK4INTEGRATOR Concrete residual Sdirk4 method.
    methods
        function obj=Sdirk4Integrator()
            obj@mdemat.common.dae.DirkIntegrator(mdemat.common.ode.methodData("sdirk4"));
        end
    end
end
