classdef Ssprk3Integrator < mdemat.common.ode.ExrkIntegrator
    %SSPRK3INTEGRATOR Concrete ordinary Ssprk3 numerical method.
    methods
        function obj=Ssprk3Integrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("ssprk3"));
        end
    end
end
