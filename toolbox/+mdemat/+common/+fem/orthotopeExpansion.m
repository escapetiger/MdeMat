function element = orthotopeExpansion(nDims, degree, options)
%ORTHOTOPEEXPANSION Compiled monic-modal or Gauss-nodal local DG expansion.
%   This representation retains the verified tensor basis normalization,
%   P/Q mode ordering, volume/face rules and reference mass/design contracts.
%   DEGREE is polynomial degree; the per-axis basis count is DEGREE+1.
arguments
    nDims (1,1) double {mustBeFinite,mustBePositive,mustBeInteger}
    degree (1,1) double {mustBeFinite,mustBeNonnegative,mustBeInteger}
    options.representation (1,1) string {mustBeMember(options.representation,["modal","nodal"])} = "modal"
    options.pattern (1,1) string {mustBeMember(options.pattern,["P","Q"])} = "Q"
end
if options.representation=="modal"
    element=mdemat.common.fem.element.ModalExpansionElement(nDims,degree,pattern=options.pattern);
else
    assert(options.pattern=="Q",'mdemat:fem:BasisPattern','The Gauss-nodal expansion uses tensor Q ordering.');
    element=mdemat.common.fem.element.NodalExpansionElement(nDims,degree);
end
end
