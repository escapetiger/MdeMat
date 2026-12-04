function recipe = morleyRecipe(cellType,options)
%MORLEYELEMENT Triangle P2, vertex values and canonical normal edge means.
arguments
    cellType = "triangle"
    options.dualVariant (1,1) string = "edgeAverage"
    options.dual (1,1) string = ""
end
t=mdemat.data.mesh.referenceCell(cellType);
if t.CellType~="triangle", error('mdemat:fem:FamilyCell','Morley supports triangles only.'); end
variant=lower(options.dualVariant); if options.dual~="", variant=lower(options.dual); end
if any(variant==["edgeaverage","normal-mean","normalmean"])
    kind="normalDerivativeMean"; variant="edgeAverage";
elseif any(variant==["normal-midpoint","normalmidpoint","midpoint"])
    kind="normalDerivativePoint"; variant="normalMidpoint";
else
    error('mdemat:fem:DualVariant','Unknown Morley dual variant.');
end
r=mdemat.common.fem.elementRecipe(t.CellType,"Morley",2,"nonconformingH2");
r.MappingKind="physicalDual"; r.DualVariant=variant;
for e=1:3, r.Dofs(end+1,1)=mdemat.common.fem.elementDof(0,e,1,"value",2); end
for e=1:3
    q=mdemat.common.fem.elementDof(1,e,1,kind,2); q.EntityCoordinates=0;
    q.Variant=variant; r.Dofs(end+1,1)=q;
end
r.NDofs=6; recipe=r;
end
