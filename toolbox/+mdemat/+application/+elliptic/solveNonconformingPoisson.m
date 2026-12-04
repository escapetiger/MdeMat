function [solution,report]=solveNonconformingPoisson(space,source,options)
%SOLVENONnonconformingH1ORMINGPOISSON Solve -div(A grad u)+c*u=f using scalar physical-dual FEM.
% Neumann data is outward A*grad(u). Static Dirichlet values are essential.
arguments
    space
    source
    options.coefficient = 1
    options.reaction = 0
    options.dirichletFacets (1,:) double = find(space.Topology.Facets.IsBoundary).'
    options.dirichlet = 0
    options.neumannFacets (1,:) double = []
    options.neumann = 0
    options.constraints = []
    options.meanValue = 0
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
solver=mdemat.application.elliptic.NonconformingPoissonSolver(space,coefficient=options.coefficient, ...
    reaction=options.reaction,quadratureDegree=options.quadratureDegree,tolerance=options.tolerance);
[solution,report]=solver.solve(source,dirichletFacets=options.dirichletFacets,dirichlet=options.dirichlet, ...
    neumannFacets=options.neumannFacets,neumann=options.neumann,constraints=options.constraints,meanValue=options.meanValue);
end
