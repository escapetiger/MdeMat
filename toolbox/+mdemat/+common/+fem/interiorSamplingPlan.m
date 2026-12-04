function plan=interiorSamplingPlan(space,pointsPerDimension,options)
%INTERIORSAMPLINGPLAN Explicit cell display topology, with independent traces.
% Compiled Grid interior nodes/Axes keep their original order. Native and
% simplex displays use closed cell samples: triangle barycentric subdivisions,
% tensor nodes including endpoints. Connectivity never joins separate cells.
% Three-dimensional unstructured/native samples declare scatter capability.
% closedCells=true also closes compiled Grid display cells. Every cell keeps
% its own endpoint traces and connectivity; neighbouring DG values are never
% averaged or connected across an interface. The default retains the legacy
% interior tensor contract for callers explicitly requesting that layout.
arguments
    space (1,1) mdemat.common.fem.Space
    pointsPerDimension {mustBeNumeric,mustBeReal,mustBeVector,mustBePositive,mustBeInteger,mustBeFinite}
    options.closedCells (1,1) logical=false
end
d=space.NDims;counts=double(pointsPerDimension(:).');
if isscalar(counts),counts=repmat(counts,1,d);end
if numel(counts)~=d,error('mdemat:fem:plotSamplingPlan:Dimension','Supply one count or one per reference direction.');end
isOldGrid=isempty(space.Element.Recipe)&&isa(space.Mesh,'mdemat.data.mesh.Grid');
interiorGrid=isOldGrid&&~options.closedCells;
if interiorGrid
    actual=counts;
else
    t=mdemat.data.mesh.referenceCell(space.Element.CellType);
    if t.Type=="simplex",actual=repmat(max(counts)+1,1,d);else,actual=max(2,counts);end
end
nmax=1;
for n=actual
    assert(nmax<=floor(2e7/n),'mdemat:fem:SamplingBudget','Reference display exceeds its point budget.');nmax=nmax*n;
end
assert(nmax<=floor(2e7/max(1,d*space.NMeshElements)),'mdemat:fem:SamplingBudget','Physical display exceeds its coordinate budget.');
connectivity=[];
if interiorGrid
    geometry=space.Element.Geometry;axes=cell(1,d);
    for a=1:d,axes{a}=geometry.Lower(a)+(geometry.Upper(a)-geometry.Lower(a))*(1:counts(a))/(counts(a)+1);end
    nodes=product(axes);
else
    t=mdemat.data.mesh.referenceCell(space.Element.CellType);
    if t.Type=="simplex"
        [nodes,connectivity]=simplexNodes(d,max(counts));
        if isempty(space.Element.Recipe)
            v=space.Element.Geometry.Vertices;nodes=v(:,1)+(v(:,2:end)-v(:,1))*nodes;
        end
    else
        box=space.Element.Geometry.BBox;axes=cell(1,d);
        for a=1:d,axes{a}=linspace(box(2*a-1),box(2*a),actual(a));end
        nodes=product(axes);
        if d==1,connectivity=[(1:actual(1)-1).',(2:actual(1)).'];
        elseif d==2
            connectivity=zeros(prod(actual-1),4);r=0;
            for j=1:actual(2)-1
                for i=1:actual(1)-1
                    r=r+1;a=i+(j-1)*actual(1);connectivity(r,:)=[a,a+1,a+1+actual(1),a+actual(1)];
                end
            end
        end
    end
end
nq=size(nodes,2);elements=1:space.NMeshElements;
coordinates=mdemat.common.fem.internal.samplingCoordinates(space,nodes,elements);
plan=struct('Nodes',nodes,'ReferenceNodes',nodes,'ReferenceWeights',[], ...
    'Coordinates',coordinates,'Permutation',1:size(coordinates,2),'PointsPerDimension',counts, ...
    'Elements',elements,'ElementCount',numel(elements), ...
    'PointElementIds',repelem(elements,nq),'TraceIds',repmat(1:nq,1,numel(elements)), ...
    'Identity',mdemat.common.fem.internal.samplingIdentity(space,nodes,[],"display",elements));
if ~isempty(connectivity)
    cells=cell(1,numel(elements));for e=1:numel(elements),cells{e}=connectivity+(e-1)*nq;end
    plan.Connectivity=vertcat(cells{:});
end
if d==3,plan.DisplayKind="points";elseif d==2,plan.DisplayKind="cellSurface";else,plan.DisplayKind="cellLines";end
if ~interiorGrid,return;end
% The tensor layout is checked as a point-to-ndgrid bijection.
physicalAxes=cell(1,d);indices=cell(1,d);shape=zeros(1,d);
for a=1:d
    physicalAxes{a}=unique(coordinates(a,:),'sorted');shape(a)=numel(physicalAxes{a});
    [found,indices{a}]=ismember(coordinates(a,:),physicalAxes{a});if ~all(found),return;end
end
if prod(shape)~=size(coordinates,2),return;end
linear=ones(1,size(coordinates,2));stride=1;
for a=1:d,linear=linear+(indices{a}-1)*stride;stride=stride*shape(a);end
if numel(unique(linear))~=numel(linear),return;end
[~,permutation]=sort(linear);plan.Axes=physicalAxes;plan.Permutation=permutation;plan.DisplayKind="tensor";
end
function nodes=product(axes)
d=numel(axes);counts=cellfun(@numel,axes);nodes=zeros(d,prod(counts));stride=1;
for a=1:d,ids=mod(floor((0:prod(counts)-1)/stride),counts(a))+1;nodes(a,:)=axes{a}(ids);stride=stride*counts(a);end
end
function [nodes,triangles]=simplexNodes(d,n)
triangles=[];nodes=zeros(d,nchoosek(n+d,d));a=0;
if d==2
    index=zeros(n+1); 
    for j=0:n
        for i=0:n-j,a=a+1;nodes(:,a)=[i;j]/n;index(i+1,j+1)=a;end
    end
    triangles=zeros(n*n,3);a=0;
    for j=0:n-1
        for i=0:n-1-j
            a=a+1;triangles(a,:)=[index(i+1,j+1),index(i+2,j+1),index(i+1,j+2)];
            if i+j<n-1,a=a+1;triangles(a,:)=[index(i+2,j+1),index(i+2,j+2),index(i+1,j+2)];end
        end
    end
else
    for k=0:n
        for j=0:n-k
            for i=0:n-j-k,a=a+1;nodes(:,a)=[i;j;k]/n;end
        end
    end
end
end
