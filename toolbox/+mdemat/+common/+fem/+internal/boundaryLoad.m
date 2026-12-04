function b=boundaryLoad(space,source,opt)
%BOUNDARYLOAD Integrate independent exterior load data against actual traces.
%   Bilinear assembly/action belongs to the actual BoundaryMassForm method.
%   This operation has no mutable algorithm state and remains a function.
if isempty(opt.facets)
    nf=1;if isnumeric(source),nf=size(source,2);end
    b=zeros(space.NGlobalDofs,nf);return
end
degree=opt.quadratureDegree;
if isempty(degree),degree=2*space.Element.EmbeddedSuperdegree+2;end
rules=mdemat.common.fem.facetQuadrature(space,opt.facets,degree=degree);
if ~isempty(rules.Interior.FacetIds)
    error('mdemat:fem:BoundaryFacet','Boundary loads require exterior facets.');
end
r=rules.Boundary;b=[];
for k=1:numel(r.FacetIds)
    cellId=r.Cells(1,k);xi=r.ReferenceMinus(:,:,k);normals=r.Normals(:,:,k);
    table=mdemat.common.fem.cellTabulation(space,xi,elements=cellId,derivativeOrder=0);
    values=traceValues(table.Values,normals,opt.trace);nv=size(values,2);
    samples=mdemat.common.fem.internal.sourceValues(source,r.Coordinates(:,:,k),nv);nf=size(samples,4);
    if isempty(b),b=zeros(space.NGlobalDofs,nf,'like',samples);end
    local=zeros(space.NLocalDofs,nf,'like',samples);
    for q=1:size(xi,2)
        local=local+conj(values(:,:,q))*reshape(samples(:,q,1,:),nv,nf)*r.Weights(1,q,k);
    end
    ids=space.dofIndices(cellId);b(ids,:)=b(ids,:)+local;
end
end
function values=traceValues(values,normals,kind)
if kind=="value",return;end
nl=size(values,1);nv=size(values,2);nq=size(values,3);
if nv~=size(normals,1)
    error('mdemat:fem:ValueShape','Normal/tangential traces require vector elements.');
end
if kind=="normal"
    out=zeros(nl,1,nq,'like',values);
    for q=1:nq,out(:,1,q)=values(:,:,q)*normals(:,q);end
    values=out;
else
    for q=1:nq,values(:,:,q)=values(:,:,q)*(eye(nv)-normals(:,q)*normals(:,q).');end
end
end
