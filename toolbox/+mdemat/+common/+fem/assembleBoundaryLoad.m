function b=assembleBoundaryLoad(space,source,options)
%ASSEMBLEBOUNDARYLOAD Exterior load; normal trace uses outward cell normal.
arguments
    space
    source
    options.facets (1,:) double = find(space.Topology.Facets.IsBoundary).'
    options.trace (1,1) string {mustBeMember(options.trace,["value","normal","tangential"])} = "value"
    options.quadratureDegree = []
end
b=mdemat.common.fem.internal.boundaryLoad(space,source,options);
end
