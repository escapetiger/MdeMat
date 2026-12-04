classdef Sdirk4Integrator < mdemat.common.dae.structured.DirkIntegrator
    %SDIRK4INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 4
    end
    methods
        function obj=Sdirk4Integrator(final)
            data=mdemat.common.ode.methodData("sdirk4");
            obj@mdemat.common.dae.structured.DirkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
