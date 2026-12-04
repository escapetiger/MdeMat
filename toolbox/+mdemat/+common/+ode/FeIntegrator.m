classdef FeIntegrator < mdemat.common.ode.ExrkIntegrator
    %FEINTEGRATOR Concrete ordinary Fe numerical method.
    methods
        function obj=FeIntegrator()
            obj@mdemat.common.ode.ExrkIntegrator(mdemat.common.ode.methodData("fe"));
        end
    end
end
