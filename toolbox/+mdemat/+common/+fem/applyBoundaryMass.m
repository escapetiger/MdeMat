function y=applyBoundaryMass(test,trial,x,options)
%APPLYBOUNDARYMASS Apply exterior trace mass using bounded local contractions.
arguments
    test
    trial
    x
    options.facets (1,:) double = find(test.Topology.Facets.IsBoundary).'
    options.coefficient = 1
    options.trace (1,1) string {mustBeMember(options.trace,["value","normal","tangential"])} = "value"
    options.quadratureDegree = []
    options.testConstraints = []
    options.trialConstraints = []
    options.action (1,1) string {mustBeMember(options.action,["forward","adjoint"])} = "forward"
end
form=mdemat.common.fem.BoundaryMassForm(test,trial,facets=options.facets,coefficient=options.coefficient, ...
    trace=options.trace,quadratureDegree=options.quadratureDegree);
y=form.apply(x,testConstraints=options.testConstraints,trialConstraints=options.trialConstraints,action=options.action);
end
