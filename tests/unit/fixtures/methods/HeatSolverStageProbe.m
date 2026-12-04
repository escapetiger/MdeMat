classdef HeatSolverStageProbe < mdemat.application.parabolic.HeatSolver
    properties
        StageCalls = [0,0,0]
    end
    methods
        function obj=HeatSolverStageProbe(varargin),obj@mdemat.application.parabolic.HeatSolver(varargin{:});end
    end
    methods (Access=protected)
        function form=createStiffnessForm(obj)
            obj.StageCalls(1)=obj.StageCalls(1)+1;
            form=ScaledStiffnessFormProbe(obj.Space,obj.Space);
        end
        function load=assembleLoad(obj,source)
            obj.StageCalls(2)=obj.StageCalls(2)+1;
            load=assembleLoad@mdemat.application.parabolic.HeatSolver(obj,source);
        end
        function value=expandSolution(obj,reduced,constraints)
            obj.StageCalls(3)=obj.StageCalls(3)+1;
            value=expandSolution@mdemat.application.parabolic.HeatSolver(obj,reduced,constraints);
        end
    end
end
