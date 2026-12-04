classdef AlgebraQrProbe < mdemat.common.linalg.LeastSquaresSolver
    properties (SetAccess=private)
        Factors=0
        Applies=0
    end
    methods
        function obj=AlgebraQrProbe(varargin),obj@mdemat.common.linalg.LeastSquaresSolver(varargin{:});end
    end
    methods (Access=protected)
        function factor=factorizeDesign(obj,A)
            obj.Factors=obj.Factors+1;factor=factorizeDesign@mdemat.common.linalg.LeastSquaresSolver(obj,A);
        end
        function x=solveFactor(obj,factor,b)
            obj.Applies=obj.Applies+1;x=solveFactor@mdemat.common.linalg.LeastSquaresSolver(obj,factor,b);
        end
    end
end
