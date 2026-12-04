classdef Ssprk2Integrator < mdemat.common.ode.ExrkIntegrator
    %SSPRK2INTEGRATOR Concrete ordinary Ssprk2 numerical method.
    methods
        function obj=Ssprk2Integrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("ssprk2"));
        end
    end
end
