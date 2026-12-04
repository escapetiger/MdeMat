classdef AlgebraFlexibleProbe < mdemat.common.linalg.FlexibleGmresSolver
    properties (SetAccess=private)
        Orthogonalizations=0
    end
    methods
        function obj=AlgebraFlexibleProbe(varargin),obj@mdemat.common.linalg.FlexibleGmresSolver(varargin{:});end
    end
    methods (Access=protected)
        function [w,h]=orthogonalize(obj,V,w,~)
            obj.Orthogonalizations=obj.Orthogonalizations+1;
            h=V'*w;w=w-V*h;correction=V'*w;w=w-V*correction;h=h+correction;
        end
        function candidate=createCopy(obj),candidate=AlgebraFlexibleProbe(obj.settings());end
    end
end
