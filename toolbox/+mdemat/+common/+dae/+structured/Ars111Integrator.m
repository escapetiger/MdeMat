classdef Ars111Integrator < mdemat.common.dae.structured.ImexrkIntegrator
    %ARS111INTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 1
    end
    methods
        function obj=Ars111Integrator(final)
            data=mdemat.common.ode.methodData("ars111");
            obj@mdemat.common.dae.structured.ImexrkIntegrator(numel(data.c),final);
            obj.AI=data.AI;
            obj.AE=data.AE;
            obj.bI=data.bI;
            obj.bE=data.bE;
            obj.c=data.c;
        end
    end
end
