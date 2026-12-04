classdef ImpIntegrator < mdemat.common.dae.structured.DirkIntegrator
    %IMPINTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=ImpIntegrator(final)
            data=mdemat.common.ode.methodData("imp");
            obj@mdemat.common.dae.structured.DirkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
