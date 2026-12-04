function element = crouzeixRaviartElement(varargin)
%CROUZEIXRAVIARTELEMENT Affine simplex P1, canonical normalized facet averages.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.CrouzeixRaviartElement(varargin{:});
end
