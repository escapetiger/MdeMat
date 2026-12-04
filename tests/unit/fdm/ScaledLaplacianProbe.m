classdef ScaledLaplacianProbe < mdemat.common.fdm.LaplacianOperator
    properties (SetAccess=private)
        StencilCalls = 0
    end
    methods
        function obj=ScaledLaplacianProbe(grid,varargin)
            obj@mdemat.common.fdm.LaplacianOperator(grid,varargin{:});
        end
    end
    methods (Access=protected)
        function stencil=buildAxisStencil(obj,nodes,order,settings)
            obj.StencilCalls=obj.StencilCalls+1;
            stencil=buildAxisStencil@mdemat.common.fdm.FiniteDifferenceOperator(obj,nodes,order,settings);
        end
        function value=termCoefficient(obj,term)
            % Coefficients change the operator; derivative certificates stay valid.
            value=2*termCoefficient@mdemat.common.fdm.FiniteDifferenceOperator(obj,term);
        end
        function value=algorithmParameters(~),value=struct('Scale',2);end
    end
end
