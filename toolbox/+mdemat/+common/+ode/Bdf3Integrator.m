classdef Bdf3Integrator < mdemat.common.ode.BdfIntegrator
    %BDF3INTEGRATOR Concrete ordinary Bdf3 numerical method.
    methods
        function obj=Bdf3Integrator()
            obj@mdemat.common.ode.BdfIntegrator(mdemat.common.ode.methodData("bdf3"));
        end
    end
end
