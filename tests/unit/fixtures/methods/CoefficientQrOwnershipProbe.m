classdef CoefficientQrOwnershipProbe < mdemat.common.linalg.LeastSquaresSolver
    properties
        Action = "none"
    end
    methods
        function obj=CoefficientQrOwnershipProbe(A),obj@mdemat.common.linalg.LeastSquaresSolver(A);end
    end
    methods (Access=protected)
        function x=solveFactor(obj,factor,b)
            switch obj.Action
                case "replace",obj.setMatrix(2*obj.Matrix);
                case "reset",obj.reset();
                case "reenter",obj.solve(b);
                case "invalid",x=NaN(size(obj.Matrix,2),size(b,2));return;
                case "shape",x=zeros(1,numel(b));return;
            end
            x=solveFactor@mdemat.common.linalg.LeastSquaresSolver(obj,factor,b);
        end
    end
end
