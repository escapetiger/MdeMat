classdef InvalidElementTransformProbe < mdemat.common.fem.element.LagrangeElement
    properties
        Fail = false
    end
    methods
        function obj=InvalidElementTransformProbe()
            obj@mdemat.common.fem.element.LagrangeElement("interval",1);
        end
    end
    methods (Access=protected)
        function [T,condition]=constructTransform(obj,D,C)
            [T,condition]=constructTransform@mdemat.common.fem.element.LagrangeElement(obj,D,C);
            if obj.Fail,T(1)=NaN;end
        end
    end
end
