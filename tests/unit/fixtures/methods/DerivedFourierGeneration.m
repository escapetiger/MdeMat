classdef DerivedFourierGeneration < mdemat.common.symbolic.FourierBasis
    properties (SetAccess=private)
        GenerationCalls = 0
        Amplitude = NaN
    end
    methods
        function obj=DerivedFourierGeneration(x,n,varargin)
            obj@mdemat.common.symbolic.FourierBasis(x,n,varargin{:});
            obj.Amplitude=-1;obj.computeExpressions();
        end
    end
    methods (Access=protected)
        function computeExpressions(obj)
            obj.GenerationCalls=obj.GenerationCalls+1;
            computeExpressions@mdemat.common.symbolic.FourierBasis(obj);
            if ~isfinite(obj.Amplitude)
                error('mdemat:test:PrematureGeneration','Derived parameters are not initialized.');
            end
            obj.Expressions=obj.Amplitude*obj.Expressions;
        end
    end
end
