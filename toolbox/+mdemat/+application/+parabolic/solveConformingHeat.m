function [solution,report,history]=solveConformingHeat(space,initial,finalTime,options)
%SOLVECONFORMINGHEAT Advance M*u_t+K*u=b with native-column common.ode steps.
% INITIAL is ng-by-nFields canonical dual coefficients. Time data uses
% sourceTime(t,X), dirichletTime(t,X), and explicit dirichletTimeDerivative(t,X).
% The fixed-P reduction includes both -K*g(t) and -M*gdot(t).
arguments
    space
    initial (:,:) {mustBeNumeric,mustBeFinite}
    finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.coefficient = 1
    options.density = 1
    options.reaction = 0
    options.robinFacets (1,:) double = []
    options.robinCoefficient = 0
    options.source = 0
    options.sourceTime = []
    options.dirichletTime = []
    options.dirichletTimeDerivative = []
    options.dirichletFacets (1,:) double = find(space.Topology.Facets.IsBoundary).'
    options.dirichlet = 0
    options.neumannFacets (1,:) double = []
    options.neumann = 0
    options.neumannTime = []
    options.robin = 0
    options.robinTime = []
    options.constraints = []
    options.dt (1,1) double {mustBePositive,mustBeFinite} = finalTime/100
    options.method (1,1) string = "be"
    options.integrator = []
    options.storeHistory (1,1) logical = false
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.observer = []
    options.stop = []
    options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
solver=mdemat.application.parabolic.HeatSolver(space,coefficient=options.coefficient, ...
    density=options.density,reaction=options.reaction,robinFacets=options.robinFacets, ...
    robinCoefficient=options.robinCoefficient,quadratureDegree=options.quadratureDegree, ...
    method=options.method,integrator=options.integrator,tolerance=options.tolerance);
[solution,report,history]=solver.solve(initial,finalTime,source=options.source, ...
    sourceTime=options.sourceTime,dirichletTime=options.dirichletTime, ...
    dirichletTimeDerivative=options.dirichletTimeDerivative, ...
    dirichletFacets=options.dirichletFacets,dirichlet=options.dirichlet, ...
    neumannFacets=options.neumannFacets,neumann=options.neumann,neumannTime=options.neumannTime, ...
    robin=options.robin,robinTime=options.robinTime, ...
    constraints=options.constraints,dt=options.dt,storeHistory=options.storeHistory, ...
    runtime=options.runtime,observer=options.observer,stop=options.stop,maxAcceptedSteps=options.maxAcceptedSteps);
end
