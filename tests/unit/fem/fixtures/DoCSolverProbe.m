classdef DoCSolverProbe < mdemat.application.parabolic.DoublyConservativeDiffusionSolver
    properties
        InitialScale = 1
        InitialCalls = 0
    end
    methods
        function obj=DoCSolverProbe(space)
            obj@mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space);
        end
    end
    methods (Access=protected)
        function value=projectInitial(obj,initial)
            obj.InitialCalls=obj.InitialCalls+1;
            value=obj.InitialScale*projectInitial@mdemat.application.parabolic.DoublyConservativeDiffusionSolver(obj,initial);
        end
        function value=spatialParameters(obj)
            value=struct('InitialScale',obj.InitialScale);
        end
    end
end
