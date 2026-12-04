function recipe = argyrisRecipe(cellType,degree,options)
%ARGYRISELEMENT Triangle P5 Cartesian vertex jets and canonical normal edge duals.
arguments
    cellType = "triangle"
    degree (1,1) double = 5
    options.dualVariant (1,1) string = "normalMidpoint"
    options.dual (1,1) string = ""
end
if degree~=5, error('mdemat:fem:Degree','The classical Argyris degree is five.'); end
r=mdemat.common.fem.vertexJetRecipe(cellType,"Argyris");
variant=lower(options.dualVariant); if options.dual~="", variant=lower(options.dual); end
if any(variant==["normalmidpoint","normal-midpoint","midpoint"])
    kind="normalDerivativePoint"; variant="normalMidpoint";
elseif any(variant==["edgeaverage","normalmean","normal-mean"])
    kind="normalDerivativeMean"; variant="edgeAverage";
else
    error('mdemat:fem:DualVariant','Unknown Argyris dual variant.');
end
r.DualVariant=variant;
for e=1:3
    q=mdemat.common.fem.elementDof(1,e,1,kind,2); q.EntityCoordinates=0; q.Variant=variant;
    r.Dofs(end+1,1)=q;
end
r.NDofs=21; recipe=r;
end
