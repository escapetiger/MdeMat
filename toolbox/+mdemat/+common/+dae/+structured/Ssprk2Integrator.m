classdef Ssprk2Integrator < mdemat.common.dae.structured.ExrkIntegrator
    %SSPRK2INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=Ssprk2Integrator(final)
            data=mdemat.common.ode.methodData("ssprk2");
            obj@mdemat.common.dae.structured.ExrkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
