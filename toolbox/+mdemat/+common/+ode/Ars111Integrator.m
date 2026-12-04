classdef Ars111Integrator < mdemat.common.ode.ImexrkIntegrator
    %ARS111INTEGRATOR Concrete ordinary Ars111 numerical method.
    methods
        function obj=Ars111Integrator()
            obj@mdemat.common.ode.ImexrkIntegrator(mdemat.common.ode.methodData("ars111"));
        end
    end
end
