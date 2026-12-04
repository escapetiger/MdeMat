function recipe = vertexJetRecipe(cellType,family)
%VERTEXJETRECIPE Shared numeric Bell/Argyris Cartesian jet descriptors.
t=mdemat.data.mesh.referenceCell(cellType);
if t.CellType~="triangle", error('mdemat:fem:FamilyCell','This vertex-jet family supports triangles only.'); end
recipe=mdemat.common.fem.elementRecipe(t.CellType,family,5,"H2");
recipe.MappingKind="physicalDual"; recipe.DualVariant="physicalCartesianVertexJets";
orders=[0,0;1,0;0,1;2,0;1,1;0,2];
for e=1:3
    for s=1:6
        if s==1, kind="value"; else, kind="derivative"; end
        q=mdemat.common.fem.elementDof(0,e,s,kind,2); q.DerivativeOrders=orders(s,:);
        recipe.Dofs(end+1,1)=q;
    end
end
recipe.NDofs=18;
end
