classdef Ars443Integrator < mdemat.common.ode.ImexrkIntegrator
    %ARS443INTEGRATOR Concrete ordinary Ars443 numerical method.
    methods
        function obj=Ars443Integrator()
            obj@mdemat.common.ode.ImexrkIntegrator(mdemat.common.ode.methodData("ars443"));
        end
    end
end
