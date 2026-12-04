function [solution,report]=solveCurlCurl(space,source,options)
%SOLVECURLCURL Positive-shift H(curl) problem with essential tangential trace.
arguments
    space
    source
    options.muInverse = 1
    options.alpha (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1
    options.facets (1,:) double = find(space.Topology.Facets.IsBoundary).'
    options.tangential = zeros(space.NDims,1)
    options.constraints = []
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
solver=mdemat.application.electromagnetic.CurlCurlSolver(space,muInverse=options.muInverse, ...
    alpha=options.alpha, ...
    quadratureDegree=options.quadratureDegree, ...
    tolerance=options.tolerance);
[solution,report]=solver.solve(source,facets=options.facets, ...
    tangential=options.tangential, ...
    constraints=options.constraints);
end
