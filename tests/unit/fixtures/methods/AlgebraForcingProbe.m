classdef AlgebraForcingProbe < mdemat.common.optimize.NewtonKrylovSolver
    properties (SetAccess=private)
        ForcingCalls=0
    end
    methods
        function obj=AlgebraForcingProbe(varargin),obj@mdemat.common.optimize.NewtonKrylovSolver(varargin{:});end
    end
    methods (Access=protected)
        function eta=updateForcing(obj,varargin)
            obj.ForcingCalls=obj.ForcingCalls+1;
            eta=min(.05,updateForcing@mdemat.common.optimize.NewtonKrylovSolver(obj,varargin{:}));
        end
    end
end
