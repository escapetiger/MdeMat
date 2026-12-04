classdef Sdirk3Integrator < mdemat.common.dae.DirkIntegrator
    %SDIRK3INTEGRATOR Concrete residual Sdirk3 method.
    methods
        function obj=Sdirk3Integrator()
            obj@mdemat.common.dae.DirkIntegrator(mdemat.common.ode.methodData("sdirk3"));
        end
    end
end
