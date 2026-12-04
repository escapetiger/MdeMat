function space = plasmaSpatialSpace(config, options)
%PLASMASPATIALSPACE Preserve the AP nodal product's Gauss coordinate choice.
% Both Grid and nonuniform interval Triangulation use nx/2 physical cells.
space = mdemat.application.discretizeBox(config,meshType=options.meshType, ...
    seed=options.meshSeed,resolutionScale=.5);
if options.meshType=="unstructured" && strcmp(config.xBasisType,'nodal')
    element = mdemat.common.fem.lagrangeElement("interval",config.xBasisOrder-1, ...
        conformity="L2",nodeSet="gauss");
    space = mdemat.common.fem.Space(space.Mesh,element);
end
end
