function tabulation = tabulateElement(element,xi,options)
%TABULATEELEMENT Physical-dual tabulation on the reference cell itself.
% For geometry-dependent recipes use cellTabulation on the actual Space.
arguments
    element
    xi double
    options.derivativeOrder (1,1) double {mustBeInteger,mustBeNonnegative} = 2
end
r=element.Recipe;
geometry=mdemat.common.fem.referenceCellGeometry(r.CellType);
space=struct('Element',element,'NMeshElements',1,'Identity',uint64(0), ...
    'cellGeometry',@(id)geometry);
tabulation=mdemat.common.fem.cellTabulation(space,xi,derivativeOrder=options.derivativeOrder);
tabulation.ReferenceCell=true;
end
