function element = morleyElement(varargin)
%MORLEYELEMENT Triangle P2, vertex values and canonical normal edge means.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.MorleyElement(varargin{:});
end
