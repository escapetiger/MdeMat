classdef Bdf2Integrator < mdemat.common.dae.BdfIntegrator
    %BDF2INTEGRATOR Concrete residual Bdf2 method.
    methods
        function obj=Bdf2Integrator()
            obj@mdemat.common.dae.BdfIntegrator(mdemat.common.ode.methodData("bdf2"));
        end
    end
end
