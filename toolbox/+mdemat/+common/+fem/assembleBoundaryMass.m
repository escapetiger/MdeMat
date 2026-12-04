function A=assembleBoundaryMass(test,trial,options)
%ASSEMBLEBOUNDARYMASS Exterior trace mass, with physical face measure.
arguments
    test
    trial = test
    options.facets (1,:) double = find(test.Topology.Facets.IsBoundary).'
    options.coefficient = 1
    options.trace (1,1) string {mustBeMember(options.trace,["value","normal","tangential"])} = "value"
    options.quadratureDegree = []
end
form=mdemat.common.fem.BoundaryMassForm(test,trial,facets=options.facets,coefficient=options.coefficient, ...
    trace=options.trace,quadratureDegree=options.quadratureDegree);
A=form.assemble();
end
