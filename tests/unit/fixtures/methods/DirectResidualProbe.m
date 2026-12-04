classdef DirectResidualProbe < mdemat.common.linalg.DirectSolver
    properties
        Offset=0
        OmitNormCache=false
    end
    properties (SetAccess=private)
        Factors=0
        Applies=0
    end
    methods
        function obj=DirectResidualProbe(varargin),obj@mdemat.common.linalg.DirectSolver(varargin{:});end
    end
    methods (Access=protected)
        function cache=prepareOperator(obj,A)
            cache=prepareOperator@mdemat.common.linalg.DirectSolver(obj,A);
            if obj.OmitNormCache,cache=rmfield(cache,'logNormA');end
        end
        function factor=factorizeSystem(obj,A)
            obj.Factors=obj.Factors+1;factor=decomposition(A);
        end
        function value=solveFactoredSystem(obj,factor,b)
            obj.Applies=obj.Applies+1;value=factor\b+obj.Offset;
        end
    end
end
