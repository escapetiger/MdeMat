classdef Esdirk3Integrator < mdemat.common.ode.DirkIntegrator
    %ESDIRK3INTEGRATOR Concrete ordinary Esdirk3 numerical method.
    methods
        function obj=Esdirk3Integrator()
            obj@mdemat.common.ode.DirkIntegrator(mdemat.common.ode.methodData("esdirk3"));
        end
    end
end
