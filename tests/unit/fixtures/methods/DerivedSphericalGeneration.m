classdef DerivedSphericalGeneration < mdemat.common.symbolic.SphericalHarmonicBasis
    properties (SetAccess=private)
        GenerationCalls = 0
    end
    methods
        function obj=DerivedSphericalGeneration(x,n,varargin)
            obj@mdemat.common.symbolic.SphericalHarmonicBasis(x,n,varargin{:});
            obj.computeExpressions();
        end
    end
    methods (Access=protected)
        function computeExpressions(obj)
            obj.GenerationCalls=obj.GenerationCalls+1;
            computeExpressions@mdemat.common.symbolic.SphericalHarmonicBasis(obj);
        end
    end
end
