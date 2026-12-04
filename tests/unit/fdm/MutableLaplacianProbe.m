classdef MutableLaplacianProbe < mdemat.common.fdm.LaplacianOperator
    properties
        Scale = 1
    end
    methods
        function obj=MutableLaplacianProbe(grid)
            obj@mdemat.common.fdm.LaplacianOperator(grid);
        end
    end
    methods (Access=protected)
        function value=termCoefficient(obj,term)
            value=obj.Scale*termCoefficient@mdemat.common.fdm.FiniteDifferenceOperator(obj,term);
        end
        function value=algorithmParameters(obj),value=struct('Scale',obj.Scale);end
    end
end
