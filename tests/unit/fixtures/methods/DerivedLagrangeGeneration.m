classdef DerivedLagrangeGeneration < mdemat.common.symbolic.LagrangeBasis
    properties (SetAccess=private)
        GenerationCalls = 0
    end
    methods
        function obj=DerivedLagrangeGeneration(x,nodes,varargin)
            obj@mdemat.common.symbolic.LagrangeBasis(x,nodes,varargin{:});
            obj.computeExpressions();
        end
    end
    methods (Access=protected)
        function computeExpressions(obj)
            obj.GenerationCalls=obj.GenerationCalls+1;
            computeExpressions@mdemat.common.symbolic.LagrangeBasis(obj);
        end
    end
end
