classdef SpatialPrimalProbe < mdemat.application.elliptic.ConformingPoissonSolver
    properties
        Scale = 1
        AssemblyCount = 0
        ChangeOnLoad = false
    end
    methods
        function obj=SpatialPrimalProbe(space)
            obj@mdemat.application.elliptic.ConformingPoissonSolver(space);
        end
    end
    methods (Access=protected)
        function parameters=spatialParameters(obj)
            parameters=struct('Scale',obj.Scale);
        end
        function form=createStiffnessForm(obj)
            obj.AssemblyCount=obj.AssemblyCount+1;
            form=mdemat.common.fem.StiffnessForm(obj.Space,obj.Space,coefficient=obj.Scale);
        end
        function load=assembleLoad(obj,source)
            if obj.ChangeOnLoad,obj.ChangeOnLoad=false;obj.Scale=obj.Scale+1;end
            load=mdemat.common.fem.assembleLoad(obj.Space,source);
        end
    end
end
