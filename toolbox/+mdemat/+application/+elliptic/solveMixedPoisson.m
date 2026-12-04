function [solution,report]=solveMixedPoisson(fluxSpace,pressureSpace,source,options)
%SOLVEMIXEDPOISSON sigma=-kappa*grad(u), div(sigma)=f with stable RT/BDM pairs.
% Pressure Dirichlet data is weak; outward normal flux is essential.
arguments
    fluxSpace
    pressureSpace
    source
    options.kappa = 1
    options.pressureFacets (1,:) double = find(fluxSpace.Topology.Facets.IsBoundary).'
    options.pressure = 0
    options.normalFacets (1,:) double = []
    options.normalFlux = 0
    options.meanPressure = 0
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
solver=mdemat.application.elliptic.MixedPoissonSolver(fluxSpace,pressureSpace,kappa=options.kappa, ...
    quadratureDegree=options.quadratureDegree, ...
    tolerance=options.tolerance);
[solution,report]=solver.solve(source,pressureFacets=options.pressureFacets, ...
    pressure=options.pressure, ...
    normalFacets=options.normalFacets, ...
    normalFlux=options.normalFlux, ...
    meanPressure=options.meanPressure);
end
