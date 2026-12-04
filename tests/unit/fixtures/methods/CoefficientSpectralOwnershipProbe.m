classdef CoefficientSpectralOwnershipProbe < mdemat.common.spm.SpectralSpace
    properties
        Action = "none"
    end
    properties (SetAccess=private)
        FactorCalls = 0
    end
    methods
        function obj=CoefficientSpectralOwnershipProbe(varargin),obj@mdemat.common.spm.SpectralSpace(varargin{:});end
    end
    methods (Access=protected)
        function factor=factorCoefficientSystem(obj,A)
            obj.FactorCalls=obj.FactorCalls+1;
            if obj.Action=="replace",obj.Mass=2*A;end
            if obj.Action=="reenter",obj.solveMoments(ones(size(A,1),1));end
            factor=factorCoefficientSystem@mdemat.common.spm.SpectralSpace(obj,A);
        end
        function x=applyCoefficientFactor(obj,factor,b)
            if obj.Action=="invalid",x=NaN(obj.NDofs,size(b,2));return;end
            x=applyCoefficientFactor@mdemat.common.spm.SpectralSpace(obj,factor,b);
        end
    end
end
