function space = discretizeBox(config, options)
%DISCRETIZEBOX Bind the retained PDE presets to an explicit mesh family.
%   S=discretizeBox(C,meshType="unstructured") uses a simplicial Pp modal
%   or nodal L2 element. Structured presets retain their original compiled
%   tensor expansion and pattern. p=C.xBasisOrder-1 in both cases; Pp and
%   tensor/pattern spaces need not have the same number of local unknowns.
%   Periodicity is selected from C.bc (empty means periodic), or C.bcType.
%   meshGrading is a positive scalar or per-axis power exponent for Grid
%   coordinates. The default 1 preserves the original uniform discretization.
arguments
    config (1,1) struct
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "structured"
    options.meshGrading {mustBeNumeric,mustBeReal,mustBeFinite,mustBePositive} = 1
    options.seed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.resolutionScale (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
end
required={'nDims','xBBox','nx','xBasisOrder','xBasisType'};
assert(all(isfield(config,required)), ...
    'mdemat:application:discretizeBox:Configuration','The preset omits required spatial parameters.');
assert(isscalar(config.nDims) && ismember(config.nDims,1:3) && ...
    numel(config.xBBox)==2*config.nDims, ...
    'mdemat:application:discretizeBox:Dimension','The dimension and box bounds must agree.');
periodic=isfield(config,'bc') && isempty(config.bc);
if isfield(config,'bcType'),periodic=strcmp(config.bcType,'periodic');end
order=config.xBasisOrder;
assert(isnumeric(order) && isreal(order) && isscalar(order) && ...
    isfinite(order) && order>=1 && order==fix(order), ...
    'mdemat:application:discretizeBox:Order','xBasisOrder must be a positive integer.');
assert(isnumeric(config.nx) && isreal(config.nx) && isvector(config.nx) && ...
    all(isfinite(config.nx) & config.nx>=1 & config.nx==fix(config.nx),'all'), ...
    'mdemat:application:discretizeBox:Resolution','nx must contain positive integer cell counts.');
degree=double(order)-1;
mesh=mdemat.common.geometry.boxMesh(config.xBBox,double(config.nx)*options.resolutionScale, ...
    type=options.meshType,grading=options.meshGrading,periodic=periodic,seed=options.seed);
representation=string(config.xBasisType);
assert(ismember(representation,["modal","nodal"]), ...
    'mdemat:application:discretizeBox:Representation','Choose modal or nodal basis data.');
if options.meshType=="structured"
    if representation=="modal"
        pattern="Q";
        if isfield(config,'xBasisPattern'),pattern=config.xBasisPattern;end
        element=mdemat.common.fem.orthotopeExpansion(config.nDims,degree,pattern=pattern);
    else
        element=mdemat.common.fem.orthotopeExpansion(config.nDims,degree,representation="nodal");
    end
else
    cellTypes=["interval","triangle","tetrahedron"];
    if representation=="modal"
        element=mdemat.common.fem.modalElement(cellTypes(config.nDims),degree);
    else
        element=mdemat.common.fem.lagrangeElement(cellTypes(config.nDims),degree,conformity="L2");
    end
end
space=mdemat.common.fem.Space(mesh,element);
end
