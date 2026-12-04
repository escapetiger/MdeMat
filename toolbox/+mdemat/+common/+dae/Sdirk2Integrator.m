classdef Sdirk2Integrator < mdemat.common.dae.DirkIntegrator
    %SDIRK2INTEGRATOR Concrete residual Sdirk2 method.
    methods
        function obj=Sdirk2Integrator()
            obj@mdemat.common.dae.DirkIntegrator(mdemat.common.ode.methodData("sdirk2"));
        end
    end
end
