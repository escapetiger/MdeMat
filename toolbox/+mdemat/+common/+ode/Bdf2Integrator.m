classdef Bdf2Integrator < mdemat.common.ode.BdfIntegrator
    %BDF2INTEGRATOR Concrete ordinary Bdf2 numerical method.
    methods
        function obj=Bdf2Integrator()
            obj@mdemat.common.ode.BdfIntegrator(mdemat.common.ode.methodData("bdf2"));
        end
    end
end
