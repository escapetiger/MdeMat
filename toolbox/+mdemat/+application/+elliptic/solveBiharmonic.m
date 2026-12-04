function [solution,report]=solveBiharmonic(space,source,options)
%SOLVEBIHARMONIC Full-Hessian clamped beam/plate, including nonconforming Morley.
arguments
    space
    source
    options.coefficient = 1
    options.facets (1,:) double = find(space.Topology.Facets.IsBoundary).'
    options.value = 0
    options.normalDerivative = []
    options.constraints = []
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
solver=mdemat.application.elliptic.BiharmonicSolver(space,coefficient=options.coefficient, ...
    quadratureDegree=options.quadratureDegree, ...
    tolerance=options.tolerance);
[solution,report]=solver.solve(source,facets=options.facets, ...
    value=options.value, ...
    normalDerivative=options.normalDerivative, ...
    constraints=options.constraints);
end
