function element = nedelecFirstElement(varargin)
%NEDELECFIRSTELEMENT H(curl) first-kind element, lowest index k=0.
%   Supports triangles, tetrahedra, quadrilaterals and hexahedra, k=0,1.
%   Canonical edge circulations and face/cell moments are integral duals.
element=mdemat.common.fem.element.NedelecFirstElement(varargin{:});
end
