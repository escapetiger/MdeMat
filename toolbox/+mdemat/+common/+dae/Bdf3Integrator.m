classdef Bdf3Integrator < mdemat.common.dae.BdfIntegrator
    %BDF3INTEGRATOR Concrete residual Bdf3 method.
    methods
        function obj=Bdf3Integrator()
            obj@mdemat.common.dae.BdfIntegrator(mdemat.common.ode.methodData("bdf3"));
        end
    end
end
