classdef EmpIntegrator < mdemat.common.ode.ExrkIntegrator
    %EMPINTEGRATOR Concrete ordinary Emp numerical method.
    methods
        function obj=EmpIntegrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("emp"));
        end
    end
end
