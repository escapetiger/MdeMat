function element = argyrisElement(varargin)
%ARGYRISELEMENT Triangle P5 Cartesian vertex jets and canonical normal edge duals.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.ArgyrisElement(varargin{:});
end
