classdef SpatialHeatProbe < mdemat.application.parabolic.HeatSolver
    properties
        Scale = 1
        AssemblyCount = 0
        ChangeOnAssembly = false
    end
    methods
        function obj=SpatialHeatProbe(space)
            obj@mdemat.application.parabolic.HeatSolver(space);
        end
    end
    methods (Access=protected)
        function parameters=spatialParameters(obj)
            parameters=struct('Scale',obj.Scale);
        end
        function form=createStiffnessForm(obj)
            obj.AssemblyCount=obj.AssemblyCount+1;
            form=mdemat.common.fem.StiffnessForm(obj.Space,obj.Space,coefficient=obj.Scale);
            if obj.ChangeOnAssembly,obj.ChangeOnAssembly=false;obj.Scale=obj.Scale+1;end
        end
    end
end
