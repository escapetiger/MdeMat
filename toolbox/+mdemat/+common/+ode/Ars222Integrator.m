classdef Ars222Integrator < mdemat.common.ode.ImexrkIntegrator
    %ARS222INTEGRATOR Concrete ordinary Ars222 numerical method.
    methods
        function obj=Ars222Integrator()
            obj@mdemat.common.ode.ImexrkIntegrator(mdemat.common.ode.methodData("ars222"));
        end
    end
end
