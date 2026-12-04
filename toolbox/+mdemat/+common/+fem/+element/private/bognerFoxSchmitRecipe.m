function recipe = bognerFoxSchmitRecipe(cellType,degree)
%BOGNERFOXSCHMITELEMENT Axis-aligned rectangular Q3 physical vertex jets.
arguments
    cellType = "quadrilateral"
    degree (1,1) double = 3
end
t=mdemat.data.mesh.referenceCell(cellType);
if t.CellType~="quadrilateral" || degree~=3
    error('mdemat:fem:FamilyCell','Bogner-Fox-Schmit supports rectangular Q3 only.');
end
r=mdemat.common.fem.elementRecipe(t.CellType,"BognerFoxSchmit",3,"H2");
r.MappingKind="physicalDual"; r.DualVariant="physicalCartesianVertexJets";
orders=[0,0;1,0;0,1;1,1];
for e=1:4
    for s=1:4
        if s==1, kind="value"; else, kind="derivative"; end
        q=mdemat.common.fem.elementDof(0,e,s,kind,2); q.DerivativeOrders=orders(s,:);
        r.Dofs(end+1,1)=q;
    end
end
r.NDofs=16; recipe=r;
end
