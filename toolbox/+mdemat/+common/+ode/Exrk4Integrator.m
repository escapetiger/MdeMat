classdef Exrk4Integrator < mdemat.common.ode.ExrkIntegrator
    %EXRK4INTEGRATOR Concrete ordinary Exrk4 numerical method.
    methods
        function obj=Exrk4Integrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("exrk4"));
        end
    end
end
