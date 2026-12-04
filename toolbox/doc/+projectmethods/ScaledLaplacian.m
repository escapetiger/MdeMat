classdef ScaledLaplacian < mdemat.common.fdm.LaplacianOperator
    %SCALEDLAPLACIAN The concrete specialization D=2*sum_j D_j^(2).
    % Derivative weight certificates remain those of each D_j^(2).
    methods
        function obj=ScaledLaplacian(grid,varargin)
            obj@mdemat.common.fdm.LaplacianOperator(grid,varargin{:});
        end
    end
    methods (Access=protected)
        function value=termCoefficient(obj,term)
            value=2*termCoefficient@mdemat.common.fdm.FiniteDifferenceOperator(obj,term);
        end
        function parameters=algorithmParameters(~),parameters=struct('Scale',2);end
    end
end
