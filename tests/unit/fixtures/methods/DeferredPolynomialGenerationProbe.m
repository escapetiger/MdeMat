classdef DeferredPolynomialGenerationProbe < mdemat.common.symbolic.LegendreBasis
    properties (SetAccess=private)
        Amplitude = NaN
        GenerationCalls = 0
    end
    methods
        function obj=DeferredPolynomialGenerationProbe(x,n,amplitude,varargin)
            obj@mdemat.common.symbolic.LegendreBasis(x,n,varargin{:});
            obj.Amplitude=amplitude;obj.computeExpressions();
        end
    end
    methods (Access=protected)
        function computeExpressions(obj)
            if ~isfinite(obj.Amplitude),error('mdemat:test:PrematurePolynomialGeneration','Leaf parameters must exist before expression generation.');end
            obj.GenerationCalls=obj.GenerationCalls+1;
            computeExpressions@mdemat.common.symbolic.OrthogonalPolynomialBasis(obj);
            obj.Expressions=obj.Amplitude*obj.Expressions;
        end
    end
end
