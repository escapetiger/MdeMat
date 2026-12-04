classdef Ssprk3Integrator < mdemat.common.dae.structured.ExrkIntegrator
    %SSPRK3INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 3
    end
    methods
        function obj=Ssprk3Integrator(final)
            data=mdemat.common.ode.methodData("ssprk3");
            obj@mdemat.common.dae.structured.ExrkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
