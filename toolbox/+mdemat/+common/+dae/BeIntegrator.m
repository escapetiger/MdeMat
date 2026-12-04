classdef BeIntegrator < mdemat.common.dae.DirkIntegrator
    %BEINTEGRATOR Concrete residual Be method.
    methods
        function obj=BeIntegrator()
            obj@mdemat.common.dae.DirkIntegrator(mdemat.common.ode.methodData("be"));
        end
    end
end
