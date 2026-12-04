classdef ScaledModalExpansionProbe < mdemat.common.fem.element.ModalExpansionElement
    % A declared normalized expansion phi^s=s*phi with Gram/design s^2 M.
    properties (SetAccess=private)
        Scale
    end
    methods
        function obj=ScaledModalExpansionProbe(scale)
            obj@mdemat.common.fem.element.ModalExpansionElement(1,1);
            obj.Scale=scale;obj.Mass=scale^2*obj.Mass;obj.Design=scale^2*obj.Design;
        end
    end
    methods (Access=protected)
        function [v,g,h]=referenceCandidates(obj,xi,order)
            [v,g,h]=referenceCandidates@mdemat.common.fem.element.ModalExpansionElement(obj,xi,order);
            v=obj.Scale.*v;g=obj.Scale.*g;h=obj.Scale.*h;
        end
        function p=elementParameters(obj),p=struct('Scale',obj.Scale);end
    end
end
