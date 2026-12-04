classdef AdvectionRecoveryProbe < mdemat.application.hyperbolic.UpwindAdvectionSolver
    properties
        Fault=""
    end
    methods
        function obj=AdvectionRecoveryProbe(space,integrator)
            obj@mdemat.application.hyperbolic.UpwindAdvectionSolver(space,integrator);
        end
    end
    methods (Access=protected)
        function [coefficients,history]=recoverSolution(obj,coefficients,history)
            switch obj.Fault
                case "row",coefficients=coefficients.';
                case "nan",coefficients(1)=NaN;
                case "fields",coefficients=[coefficients,coefficients];
                case "historyNaN",history.Coefficients(1,1)=NaN;
                case "missing",history=rmfield(history,'Time');
                case "historyEndpoint",history.Coefficients(1,end)=history.Coefficients(1,end)+1;
            end
        end
    end
end
