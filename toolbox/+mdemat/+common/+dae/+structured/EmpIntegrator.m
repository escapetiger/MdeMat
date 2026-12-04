classdef EmpIntegrator < mdemat.common.dae.structured.ExrkIntegrator
    %EMPINTEGRATOR Constrained workspace using the shared immutable tableau.
    properties (Constant)
        Order = 2
    end
    methods
        function obj=EmpIntegrator(final)
            data=mdemat.common.ode.methodData("emp");
            obj@mdemat.common.dae.structured.ExrkIntegrator(numel(data.c),final);
            obj.A=data.A;
            obj.b=data.b;
            obj.c=data.c;
        end
    end
end
