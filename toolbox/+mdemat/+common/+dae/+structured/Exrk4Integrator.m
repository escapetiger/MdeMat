classdef Exrk4Integrator < mdemat.common.dae.structured.ExrkIntegrator
    %EXRK4INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 4
    end
    methods
        function obj=Exrk4Integrator(final)
            data=mdemat.common.ode.methodData("exrk4");
            obj@mdemat.common.dae.structured.ExrkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
