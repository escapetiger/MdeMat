function element = raviartThomasElement(varargin)
%RAVIARTTHOMASELEMENT H(div) RT_k, with lowest order indexed by k=0.
%   Supports triangles, tetrahedra, quadrilaterals and hexahedra, k=0,1.
%   Facet and cell integral moments use orthonormal reference test bases.
element=mdemat.common.fem.element.RaviartThomasElement(varargin{:});
end
