function element = hermiteElement(varargin)
%HERMITEELEMENT Cubic physical Cartesian vertex jets (H2 only in 1D).
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.HermiteElement(varargin{:});
end
