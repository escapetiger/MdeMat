classdef Sdirk2Integrator < mdemat.common.dae.structured.DirkIntegrator
    %SDIRK2INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=Sdirk2Integrator(final)
            data=mdemat.common.ode.methodData("sdirk2");
            obj@mdemat.common.dae.structured.DirkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
