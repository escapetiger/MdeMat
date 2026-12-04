function [solution, report, history] = solveAdvection(problem, space, integrator, options)
%SOLVEADVECTION Compose DG transport kernels with an explicit ODE workspace.
%   method="uwdg" uses conservative upwind assembly. method="sldg" uses the
%   conservative characteristic overlap: uniform tensor expansions use their
%   reference-cell fast path; other Cartesian spaces use rectangular overlaps,
%   and affine simplices use convex intersections in one to three dimensions. Periodic
%   simplex facets must be paired. Prescribed SL inflow requires a convex
%   domain; upwind DG also supports nonconvex domains.
%   specularTransportProblem supplies a reflection-closed velocity family.
%   Its coefficient columns follow velocity order, its report includes total
%   weighted and branchwise masses, and its checkpoint binds velocities,
%   weights, actual FE space and spatial method before restoring ODE history.
%   No exact reference, observer or file is constructed by default.
%   runtime=struct(...) enables reporting for the accepted ODE segment only;
%   AssemblySeconds remains the separate spatial assembly measurement.
arguments
    problem (1, 1) struct
    space mdemat.common.fem.Space
    integrator mdemat.common.dae.structured.ConstrainedIntegrator
    options.dt (1, 1) double {mustBeFinite, mustBePositive}
    options.method (1, 1) string {mustBeMember(options.method, ["uwdg", "sldg"])} = "uwdg"
    options.storeHistory (1, 1) logical = false
    options.maxSteps (1, 1) double {mustBeNonnegative} = Inf
    options.checkpoint (1, 1) struct = struct()
    options.runtime (1, 1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.observer = []
end
if options.method=="uwdg"
    solver=mdemat.application.hyperbolic.UpwindAdvectionSolver(space,integrator);
else
    solver=mdemat.application.hyperbolic.SemiLagrangianAdvectionSolver(space,integrator);
end
[solution,report,history]=solver.solve(problem,dt=options.dt, ...
    storeHistory=options.storeHistory,maxSteps=options.maxSteps, ...
    checkpoint=options.checkpoint,runtime=options.runtime,observer=options.observer);
end
