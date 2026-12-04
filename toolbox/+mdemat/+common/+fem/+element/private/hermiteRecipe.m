function recipe = hermiteRecipe(cellType,degree)
%HERMITEELEMENT Cubic physical Cartesian vertex jets (H2 only in 1D).
arguments
    cellType
    degree (1,1) double = 3
end
t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims;
if degree~=3 || (d>1 && t.Type~="simplex")
    error('mdemat:fem:FamilyCell','Cubic Hermite supports interval, triangle and tetrahedron.');
end
if d==1, conformity="H2"; else, conformity="H1"; end
r=mdemat.common.fem.elementRecipe(t.CellType,"Hermite",3,conformity);
r.MappingKind="physicalDual"; r.DualVariant="physicalCartesianVertexJets";
for e=1:size(t.Vertices,2)
    q=mdemat.common.fem.elementDof(0,e,1,"value",d); r.Dofs(end+1,1)=q;
    for a=1:d
        q=mdemat.common.fem.elementDof(0,e,a+1,"derivative",d);
        q.DerivativeOrders(a)=1; r.Dofs(end+1,1)=q;
    end
end
if d==2
    q=mdemat.common.fem.elementDof(2,1,1,"value",d); q.EntityCoordinates=[1;1]/3;
    r.Dofs(end+1,1)=q;
elseif d==3
    for e=1:numel(t.Entities{3})
        q=mdemat.common.fem.elementDof(2,e,1,"valueMean",d); q.Variant="normalized";
        r.Dofs(end+1,1)=q;
    end
end
r.NDofs=numel(r.Dofs); recipe=r;
end
