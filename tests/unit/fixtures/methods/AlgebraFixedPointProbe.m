classdef AlgebraFixedPointProbe < mdemat.common.optimize.FixedPointSolver
    properties (SetAccess=private)
        Updates=0
    end
    methods
        function obj=AlgebraFixedPointProbe(varargin),obj@mdemat.common.optimize.FixedPointSolver(varargin{:});end
    end
    methods (Access=protected)
        function update=computeUpdate(obj,~,residual,~),obj.Updates=obj.Updates+1;update=.5*residual;end
    end
end
