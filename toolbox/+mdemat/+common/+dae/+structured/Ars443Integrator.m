classdef Ars443Integrator < mdemat.common.dae.structured.ImexrkIntegrator
    %ARS443INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 3
    end
    methods
        function obj=Ars443Integrator(final)
            data=mdemat.common.ode.methodData("ars443");
            obj@mdemat.common.dae.structured.ImexrkIntegrator(numel(data.c),final);
            obj.AI=data.AI;
            obj.AE=data.AE;
            obj.bI=data.bI;
            obj.bE=data.bE;
            obj.c=data.c;
        end
    end
end
