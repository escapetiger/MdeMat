classdef HeunIntegrator < mdemat.common.dae.structured.ExrkIntegrator
    %HEUNINTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=HeunIntegrator(final)
            data=mdemat.common.ode.methodData("heun");
            obj@mdemat.common.dae.structured.ExrkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
