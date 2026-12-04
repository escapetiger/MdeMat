classdef CoefficientAngularOwnershipProbe < mdemat.custom.kinetic.AngularSampleSpace
    properties
        Action = "none"
    end
    properties (SetAccess=private)
        FactorCalls = 0
    end
    methods
        function obj=CoefficientAngularOwnershipProbe(varargin),obj@mdemat.custom.kinetic.AngularSampleSpace(varargin{:});end
    end
    methods (Access=protected)
        function factor=factorCoefficientSystem(obj,A)
            obj.FactorCalls=obj.FactorCalls+1;
            if obj.Action=="replace",obj.Mass=2*A;end
            factor=factorCoefficientSystem@mdemat.custom.kinetic.AngularSampleSpace(obj,A);
        end
        function x=applyCoefficientFactor(obj,factor,b)
            if obj.Action=="invalid",x=NaN(obj.NDofs,size(b,2));return;end
            x=applyCoefficientFactor@mdemat.custom.kinetic.AngularSampleSpace(obj,factor,b);
        end
    end
end
