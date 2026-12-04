classdef Ars222Integrator < mdemat.common.dae.structured.ImexrkIntegrator
    %ARS222INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=Ars222Integrator(final)
            data=mdemat.common.ode.methodData("ars222");
            obj@mdemat.common.dae.structured.ImexrkIntegrator(numel(data.c),final);
            obj.AI=data.AI;
            obj.AE=data.AE;
            obj.bI=data.bI;
            obj.bE=data.bE;
            obj.c=data.c;
        end
    end
end
