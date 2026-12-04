classdef RepresentationSpectralSpace < mdemat.common.spm.SpectralSpace
    properties (SetAccess=private)
        FactorCalls=0
        SolveCalls=0
    end
    methods
        function obj=RepresentationSpectralSpace(varargin),obj@mdemat.common.spm.SpectralSpace(varargin{:});end
    end
    methods (Access=protected)
        function value=createCopy(obj)
            value=RepresentationSpectralSpace(obj.Basis,obj.Domain,obj.Measure,[], ...
                mass=obj.Mass,design=obj.Design,representation=obj.RepresentationType,reduction=obj.DimReduction);
        end
        function factor=factorCoefficientSystem(obj,matrix)
            obj.FactorCalls=obj.FactorCalls+1;factor=factorCoefficientSystem@mdemat.common.spm.SpectralSpace(obj,matrix);
        end
        function value=applyCoefficientFactor(obj,factor,right)
            obj.SolveCalls=obj.SolveCalls+1;value=applyCoefficientFactor@mdemat.common.spm.SpectralSpace(obj,factor,right);
        end
    end
end
