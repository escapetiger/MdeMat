function element = bognerFoxSchmitElement(varargin)
%BOGNERFOXSCHMITELEMENT Axis-aligned rectangular Q3 physical vertex jets.
%   The returned concrete method retains real overridable element stages.
element=mdemat.common.fem.element.BognerFoxSchmitElement(varargin{:});
end
