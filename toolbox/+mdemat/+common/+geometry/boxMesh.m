function mesh = boxMesh(bounds, resolution, options)
%BOXMESH Structured boxes or reproducible affine simplicial box meshes.
%   M=boxMesh(B,N,type="unstructured") subdivides each Cartesian cell by
%   the conforming Kuhn triangulation and perturbs interior vertices. The
%   boundary lattice is fixed, so opposite periodic facets match exactly.
%   This is a simplicial mesh with independent physical vertex coordinates,
%   not a second Grid representation. Refinement uses geometry.refineMesh.
%
%   B contains alternating lower/upper endpoints; N counts cells per axis.
%   The local random stream never changes MATLAB's global random state.
%   grading=gamma uses x=l+(u-l)*(i/n)^gamma on structured axes; gamma
%   is positive and scalar or per-axis. grading=1 retains the affine Grid.
%   Nonunit grading is intentionally restricted to structured meshes.
arguments
    bounds {mustBeNumeric,mustBeReal,mustBeFinite}
    resolution {mustBeNumeric,mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
    options.type (1,1) string {mustBeMember(options.type,["structured","unstructured"])} = "structured"
    options.grading {mustBeNumeric,mustBeReal,mustBeFinite,mustBePositive} = 1
    options.periodic (1,1) logical = false
    options.seed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
    options.perturbation (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0.08
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 512*1024^2
end
assert(isvector(bounds) && mod(numel(bounds),2)==0 && ...
    numel(bounds)>=2 && numel(bounds)<=6, ...
    'mdemat:geometry:boxMesh:Bounds','Supply one to three alternating bound pairs.');
bounds=reshape(double(bounds),2,[]); d=size(bounds,2);
width=diff(bounds,1,1);
assert(all(isfinite(width) & width>0), ...
    'mdemat:geometry:boxMesh:Bounds','Box side lengths must be finite and positive.');
assert(isvector(resolution) && numel(resolution)==d, ...
    'mdemat:geometry:boxMesh:Resolution','Supply one cell count per coordinate.');
resolution=reshape(double(resolution),1,[]);
assert(options.seed<=double(intmax('uint32')) && options.perturbation<=0.1, ...
    'mdemat:geometry:boxMesh:Parameters','Seed must fit uint32 and perturbation must not exceed 0.1.');
grading=options.grading;
assert(isvector(grading) && (isscalar(grading) || numel(grading)==d), ...
    'mdemat:geometry:boxMesh:Grading','Supply one positive grading exponent or one per coordinate.');
grading=reshape(double(grading),1,[]);
if isscalar(grading),grading=repmat(grading,1,d);end
if options.type=="structured"
    if all(grading==1)
        mesh=mdemat.data.mesh.Grid.uniform(bounds(:),resolution);
    else
        % Only explicit graded axes are allocated. Tensor mesh incidence is
        % still provided by Grid's native indexer, rather than duplicated.
        assert(all(resolution<=flintmax-1) && 32*sum(resolution+1)<=options.maxBytes, ...
            'mdemat:geometry:boxMesh:Capacity','Graded axes exceed their explicit-data budget.');
        axes=cell(1,d);
        for axis=1:d
            s=(0:resolution(axis))/resolution(axis);
            x=bounds(1,axis)+width(axis)*s.^grading(axis);
            x([1,end])=bounds(:,axis).';
            spacings=diff(x);
            assert(all(isfinite(x)) && all(isfinite(spacings) & spacings>0), ...
                'mdemat:geometry:boxMesh:GradingResolution', ...
                'Graded coordinates must resolve strictly positive finite cell widths.');
            axes{axis}=x;
        end
        mesh=mdemat.data.mesh.Grid(axes);
    end
    return
end
assert(all(grading==1),'mdemat:geometry:boxMesh:GradingMeshType', ...
    'Nonunit grading currently requires a structured Grid; use grading=1 for simplicial meshes.');
nv=prod(resolution+1); nc=prod(resolution); ns=factorial(d)*nc;
% Includes vertex arrays, simplex incidence, affine maps and construction
% work arrays. This is a conservative explicit-data budget, not a claim
% about MATLAB's process peak or native sparse allocator.
bytes=8*(4*d*nv+(4*(d+1)+3*d*d)*ns);
assert(all(isfinite([nv,nc,ns,bytes])) && nv<=flintmax && ...
    ns<=flintmax && bytes<=options.maxBytes, ...
    'mdemat:geometry:boxMesh:Capacity','Simplicial construction exceeds its explicit-data budget.');
axes=cell(1,d); coordinates=cell(1,d);
for axis=1:d
    axes{axis}=linspace(bounds(1,axis),bounds(2,axis),resolution(axis)+1);
end
[coordinates{:}]=ndgrid(axes{:});
vertices=zeros(nv,d); boundary=false(nv,1);
for axis=1:d
    vertices(:,axis)=coordinates{axis}(:);
    boundary=boundary | vertices(:,axis)==bounds(1,axis) | vertices(:,axis)==bounds(2,axis);
end
interior=find(~boundary);
if options.perturbation>0 && ~isempty(interior)
    stream=RandStream('mt19937ar','Seed',options.seed);
    spacing=width./resolution;
    vertices(interior,:)=vertices(interior,:)+(2*rand(stream,numel(interior),d)-1) ...
        .*(options.perturbation*spacing);
end
% In coordinates normalized by each axis spacing, the perturbation bound
% gives ||grad(displacement)||_inf <= 2*d*0.1<1 on every Kuhn simplex.
% Positive physical axis scaling preserves orientation, so cells cannot fold.
linear=(0:nc-1).'; stride=[1,cumprod(resolution(1:end-1)+1)];
base=ones(nc,1);
for axis=1:d
    index=mod(floor(linear/prod(resolution(1:axis-1))),resolution(axis));
    base=base+stride(axis)*index;
end
orders=perms(1:d); elements=zeros(ns,d+1);
for k=1:size(orders,1)
    elements((k-1)*nc+(1:nc),:)=base+[0,cumsum(stride(orders(k,:)))];
end
mesh=mdemat.data.mesh.Triangulation(vertices,elements);
if options.periodic
    mesh.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces(mesh,bounds(:)));
end
end
