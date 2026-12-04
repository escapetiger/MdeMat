function element = bellElement(varargin)
%BELLELEMENT Physical triangle Bell space: P5 with cubic normal edge traces.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.BellElement(varargin{:});
end
