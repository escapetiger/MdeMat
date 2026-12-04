classdef Sdirk3Integrator < mdemat.common.dae.structured.DirkIntegrator
    %SDIRK3INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 3
    end
    methods
        function obj=Sdirk3Integrator(final)
            data=mdemat.common.ode.methodData("sdirk3");
            obj@mdemat.common.dae.structured.DirkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
