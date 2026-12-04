function [solution, report, history] = solveDiffusion(problem, space, integrator, options)
%SOLVEDIFFUSION Compose the original LDG elimination with generic ODE stages.
%   runtime=struct(...) enables reporting for the accepted ODE segment only;
%   default calls create no observer. AssemblySeconds is measured separately.
arguments
    problem (1, 1) struct
    space mdemat.common.fem.Space
    integrator mdemat.common.dae.structured.ConstrainedIntegrator
    options.dt (1, 1) double {mustBeFinite, mustBePositive}
    options.penaltyType (2, 2) cell = {'boundary', 'right'; 'left', ''}
    options.storeHistory (1, 1) logical = false
    options.maxSteps (1, 1) double {mustBeNonnegative} = Inf
    options.checkpoint (1, 1) struct = struct()
    options.runtime (1, 1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
end
solver=mdemat.application.parabolic.LdgDiffusionSolver(space,integrator,penaltyType=options.penaltyType);
[solution,report,history]=solver.solve(problem,dt=options.dt, ...
    storeHistory=options.storeHistory,maxSteps=options.maxSteps, ...
    checkpoint=options.checkpoint,runtime=options.runtime);
end
