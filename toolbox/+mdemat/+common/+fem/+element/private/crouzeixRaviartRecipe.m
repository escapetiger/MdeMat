function recipe = crouzeixRaviartRecipe(cellType,degree)
%CROUZEIXRAVIARTELEMENT Affine simplex P1, canonical normalized facet averages.
arguments
    cellType
    degree (1,1) double = 1
end
t=mdemat.data.mesh.referenceCell(cellType);
if t.Type~="simplex" || degree~=1
    error('mdemat:fem:FamilyCell','CR supports degree one triangles and tetrahedra.');
end
d=t.NDims; r=mdemat.common.fem.elementRecipe(t.CellType,"CrouzeixRaviart",1,"nonconformingH1");
r.DualVariant="facetAverage";
for e=1:numel(t.Entities{d})
    q=mdemat.common.fem.elementDof(d-1,e,1,"valueMean",d); q.Variant="normalized";
    r.Dofs(end+1,1)=q;
end
r.NDofs=numel(r.Dofs); recipe=r;
end
