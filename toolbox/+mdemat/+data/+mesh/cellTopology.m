function topology = cellTopology(mesh,options)
%CELLTOPOLOGY Canonical vertex-defined entities of an immutable affine mesh.
%   Vertices is d-by-nv, Cells is ne-by-nLocalVertices. CellEntities{k+1}
%   maps each cell's k-dimensional entities to canonical global IDs.
%   Connectivity, rather than coordinate equality, defines shared entities.
%   Full topology is an explicit expansion. Grid expansion is conservatively
%   bounded to 512 MiB by default, before NDGRID/UNIQUE/struct allocations.
%   Selected Grid geometry and implicit tensor H1 DoFs do not need this table.
arguments
    mesh (1,1) mdemat.data.mesh.Mesh
    options.maxBytes (1,1) double {mustBePositive,mustBeFinite} = 512*1024^2
end
d=mesh.NDims;
assert(d>=1 && d<=3,'mdemat:mesh:CellDimension','Cell topology supports dimensions one to three.');
if isa(mesh,'mdemat.data.mesh.Grid')
    names=["interval","quadrilateral","hexahedron"];
    reference=mdemat.data.mesh.referenceCell(names(d));
    estimate=gridExpansionBytes(mesh.Resolution,d);
    assert(estimate<=options.maxBytes,'mdemat:mesh:TopologyExpansionBudget', ...
        'Full Grid topology requires an estimated %.3g bytes, exceeding maxBytes %.3g. Use selected-cell geometry/implicit DoFs or explicitly budget cellTopology.',estimate,options.maxBytes);
    axes=mesh.Vertices; grids=cell(1,d); [grids{:}]=ndgrid(axes{:});
    vertices=zeros(d,numel(grids{1}));
    for a=1:d,vertices(a,:)=grids{a}(:).';end
    resolution=mesh.Resolution;
    cellAxes=arrayfun(@(n)1:n,resolution,'UniformOutput',false);
    [grids{:}]=ndgrid(cellAxes{:});
    multi=zeros(mesh.NElements,d);
    for a=1:d,multi(:,a)=grids{a}(:);end
    cells=ones(mesh.NElements,2^d);
    stride=[1,cumprod(resolution(1:end-1)+1)];
    for a=1:d
        cells=cells+(multi(:,a)-1+bitget(0:2^d-1,a))*stride(a);
    end
elseif isa(mesh,'mdemat.data.mesh.Triangulation')
    names=["interval","triangle","tetrahedron"];
    reference=mdemat.data.mesh.referenceCell(names(d));
    vertices=mesh.Vertices.';cells=mesh.Elements;
else
    error('mdemat:mesh:UnsupportedTopology','Supply a Grid or full-dimensional Triangulation.');
end

ne=size(cells,1);entities=cell(1,d+1);cellEntities=cell(1,d+1);
for k=0:d
    local=reference.Entities{k+1};nlocal=numel(local);width=numel(local{1});
    raw=zeros(ne*nlocal,width);
    for j=1:nlocal,raw((j-1)*ne+(1:ne),:)=cells(:,local{j});end
    [~,first,index]=unique(sort(raw,2),'rows');
    map=reshape(index,ne,nlocal);cellEntities{k+1}=map;
    empty=struct('VertexIds',[],'Vertices',[],'Dimension',k,'Type',"simplex", ...
        'TangentFrame',[],'Normal',[],'Measure',[]);
    list=repmat(empty,numel(first),1);
    for j=1:numel(first)
        ids=canonicalVertices(raw(first(j),:),k);
        x=vertices(:,ids);
        if isa(mesh,'mdemat.data.mesh.Grid')&&k>0
            owner=1+mod(first(j)-1,ne);[~,localIds]=ismember(ids,cells(owner,:));
            ref=reference.Vertices(:,localIds);
            if k==2&&size(ref,2)==4,columns=[2,4];
            elseif k==3&&size(ref,2)==8,columns=[2,3,5];else,columns=2:k+1;end
            edges=mesh.computeElementJacobians(owner)*(ref(:,columns)-ref(:,1));
            [frame,normal,measure]=entityFrame(x,k,d,edges);
        else,[frame,normal,measure]=entityFrame(x,k,d);end
        kind="simplex";if numel(ids)>k+1,kind="tensor";end
        list(j)=struct('VertexIds',ids,'Vertices',x,'Dimension',k,'Type',kind, ...
            'TangentFrame',frame,'Normal',normal,'Measure',measure);
    end
    entities{k+1}=list;
end
facetMap=cellEntities{d};nf=numel(entities{d});owners=zeros(nf,2);localFaces=owners;
for c=1:ne
    for f=1:size(facetMap,2)
        id=facetMap(c,f);side=1+(owners(id,1)~=0);
        assert(side==1 || owners(id,2)==0,'mdemat:mesh:Nonmanifold','A facet has more than two incident cells.');
        owners(id,side)=c;localFaces(id,side)=f;
    end
end
normal=zeros(d,nf);measure=zeros(nf,1);ids=cell(nf,1);
for f=1:nf
    entity=entities{d}(f);n=entity.Normal;
    if isa(mesh,'mdemat.data.mesh.Grid')
        owner=owners(f,1);[~,localIds]=ismember(entity.VertexIds,cells(owner,:));
        displacement=mesh.computeElementJacobians(owner)* ...
            (mean(reference.Vertices(:,localIds),2)-mean(reference.Vertices,2));
    else
        center=mean(vertices(:,cells(owners(f,1),:)),2);
        displacement=mean(entity.Vertices,2)-center;
    end
    if dot(n,displacement)<0,n=-n;end
    normal(:,f)=n;measure(f)=entity.Measure;ids{f}=entity.VertexIds;
end
facets=struct('Cells',owners,'LocalFaces',localFaces,'IsBoundary',owners(:,2)==0, ...
    'VertexIds',{ids},'Normals',normal,'Measure',measure);
topology=struct('CellType',reference.CellType,'Reference',reference, ...
    'Vertices',vertices,'Cells',cells,'Entities',{entities}, ...
    'CellEntities',{cellEntities},'Facets',facets);
end

function ids=canonicalVertices(ids,k)
if k==0,return;end
if k==2 && numel(ids)==4
    [~,start]=min(ids);ids=circshift(ids,[0,1-start]);
    if ids(2)>ids(4),ids=ids([1,4,3,2]);end
elseif numel(ids)==k+1 || k==1
    ids=sort(ids);
end
end

function [frame,normal,measure]=entityFrame(x,k,d,edges)
normal=[];
if k==0
    frame=zeros(d,0);measure=1;
    if d==1,normal=1;end
    return
end
if k==2 && size(x,2)==4
    columns=[2,4];
elseif k==3 && size(x,2)==8
    columns=[2,3,5];
else
    columns=2:k+1;
end
if nargin<4,edges=x(:,columns)-x(:,1);end
[frame,r]=qr(edges,0);
% QR signs are tied to the actual oriented entity edges.
sgn=sign(diag(r));sgn(sgn==0)=1;frame=frame.*sgn.';
measure=prod(abs(diag(r)));
if size(x,2)==k+1,measure=measure/factorial(k);end
if k==d-1
    if d==2,normal=[frame(2,1);-frame(1,1)];
    elseif d==3,normal=cross(frame(:,1),frame(:,2));normal=normal/norm(normal);end
end
end

function bytes=gridExpansionBytes(resolution,d)
ne=prod(resolution);nv=prod(resolution+1);
bytes=8*(2*d*nv+3*d*ne+2^d*ne);
peakRaw=0;
for k=0:d
    if k==0,sets=zeros(1,0);else,sets=nchoosek(1:d,k);end
    count=0;
    for row=1:size(sets,1)
        shape=resolution+1;shape(sets(row,:))=resolution(sets(row,:));count=count+prod(shape);
    end
    % Numeric fields plus a conservative MATLAB struct/cell header allowance.
    bytes=bytes+count*(512+8*((d+1)*2^k+d*k+d+2));
    nlocal=nchoosek(d,k)*2^(d-k);
    peakRaw=max(peakRaw,8*ne*nlocal*(4*2^k+3));
    bytes=bytes+8*ne*nlocal;
end
bytes=bytes+peakRaw;
end
