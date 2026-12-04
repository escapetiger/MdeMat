classdef ReferenceExpansionProbe < mdemat.common.fem.element.NodalExpansionElement
    properties
        Queries = {}
    end
    methods
        function obj=ReferenceExpansionProbe(varargin),obj@mdemat.common.fem.element.NodalExpansionElement(varargin{:});end
    end
    methods (Access=protected)
        function [v,g,h]=referenceCandidates(obj,xi,order)
            obj.Queries{end+1}=xi;
            [v,g,h]=referenceCandidates@mdemat.common.fem.element.NodalExpansionElement(obj,xi,order);
        end
    end
end
