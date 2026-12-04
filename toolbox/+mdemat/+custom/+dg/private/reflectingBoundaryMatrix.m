function matrix=reflectingBoundaryMatrix(space,velocities,partners)
%REFLECTINGBOUNDARYMATRIX Physical DG inflow coupling at axis-aligned walls.
% A_(r,s)|K = (v_r.n) M_K^(-1) integral_wall conj(phi_K)*phi_K^T,
% where v_r.n<0 and s is its reflected outgoing velocity. The full solver
% uses -A as the time generator. Opposite equal-weight velocity fluxes then
% cancel exactly in the physical total-mass balance.
d=space.NDims;nl=space.NLocalDofs;ng=space.NGlobalDofs;nv=size(velocities,2);
mesh=space.Mesh;cells=mesh.getBoundaryElements();degree=2*space.Element.EmbeddedSuperdegree;
[nodes,weights]=mdemat.common.fem.referenceRule(space.Element.CellType,degree);
reference=reshape(space.Element.Geometry.BBox,2,[]);extent=diff(reference,1,1).';
nodes=reference(1,:).'+(nodes+.5).*extent;weights=weights*prod(extent);
localBytes=64*(d+1)^2*nl*numel(weights)+64*nl^2;budget=128*1024^2;
if ~isfinite(localBytes)||localBytes+64>budget
    error('mdemat:dg:ReflectionMemoryBudget','The local reflecting-wall workspace exceeds 128 MiB.');
end
buffer=mdemat.common.fem.internal.cooBuffer(ng*nv,ng*nv,budget-localBytes, ...
    min(numel(cells)*nl^2*nv*2*d,2^24));
resolution=mesh.Resolution;
for cellId=reshape(cells,1,[])
    geometry=space.cellGeometry(cellId);multi=mesh.Indexer.linearToMulti(cellId);
    table=space.Element.tabulateCell(geometry,nodes,0);V=reshape(table.Values,nl,[]);
    mass=(conj(V).*(weights*abs(geometry.Determinant)))*V.';
    [factor,status]=chol((mass+mass')/2);
    if status~=0,error('mdemat:dg:ReflectionMass','The physical scalar cell mass must be positive definite.');end
    ids=space.dofIndices(cellId);facets=geometry.Entities{d};
    for face=1:numel(facets)
        entity=facets{face};normal=entity.OutwardNormal(:);[~,axis]=max(abs(normal));
        aligned=zeros(d,1);aligned(axis)=sign(normal(axis));
        if any(~isfinite(normal))||norm(normal-aligned,Inf)>256*eps
            error('mdemat:dg:ReflectionNormal','Reflecting Grid walls must have unit coordinate-axis normals.');
        end
        if (normal(axis)<0&&multi(axis)~=1)|| ...
                (normal(axis)>0&&multi(axis)~=resolution(axis)),continue;end
        [xi,w,~,~,measure]=mdemat.common.fem.entityRule(entity,degree);
        trace=space.Element.tabulateCell(geometry,xi,0);values=reshape(trace.Values,nl,[]);
        moments=(conj(values).*(w*measure))*values.';
        local=factor\(factor'\moments);
        speed=velocities.'*normal;
        for branch=reshape(find(speed<0),1,[])
            reflected=partners(branch,axis);
            buffer=mdemat.common.fem.internal.cooAppend(buffer, ...
                ids+(branch-1)*ng,ids+(reflected-1)*ng,speed(branch)*local);
        end
    end
end
matrix=mdemat.common.fem.internal.cooFinish(buffer);
end
