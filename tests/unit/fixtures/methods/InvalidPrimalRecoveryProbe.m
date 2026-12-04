classdef InvalidPrimalRecoveryProbe < mdemat.application.elliptic.ConformingPoissonSolver
    properties (Access=private)
        Defect
    end
    methods
        function obj=InvalidPrimalRecoveryProbe(space,defect)
            if nargin<2,defect="nonfinite";end
            obj@mdemat.application.elliptic.ConformingPoissonSolver(space);
            obj.Defect=string(defect);
        end
    end
    methods (Access=protected)
        function value=recoverSolution(obj,varargin)
            value=recoverSolution@mdemat.application.elliptic.PrimalPoissonSolver(obj,varargin{:});
            switch obj.Defect
                case "nonfinite",value.U(:)=NaN;
                case "shape",value.U=value.U.';value.Coefficients=value.U;
                case "missing",value=rmfield(value,'Constraints');
                case "inconsistent",value.Coefficients=value.U+1;
            end
        end
    end
end
