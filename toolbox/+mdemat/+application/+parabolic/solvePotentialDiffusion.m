function [solution,report,continuation]=solvePotentialDiffusion(problem,space,interval,options)
%SOLVEPOTENTIALDIFFUSION Construct a concrete periodic DoC-LDG method owner.
arguments
    problem (1,1) struct
    space (1,1) mdemat.common.fem.Space
    interval (1,2) double {mustBeReal,mustBeFinite}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.integrator = []
    options.penaltyFactor (1,1) double = 4
    options.quadratureDegree = []
    options.maxBytes (1,1) double = 128*1024^2
    options.initialCoefficients = []
    options.history (1,1) logical = false
    options.maxAcceptedSteps (1,1) double = Inf
    options.observer = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.continuation (1,1) struct = struct()
    options.modelIdentity (1,1) struct = struct()
    options.checkpoint = []
end
solver=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space,integrator=options.integrator, ...
    penaltyFactor=options.penaltyFactor,quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
[solution,report,continuation]=solver.solve(problem,interval,dt=options.dt, ...
    initialCoefficients=options.initialCoefficients,history=options.history,maxAcceptedSteps=options.maxAcceptedSteps, ...
    observer=options.observer,runtime=options.runtime,continuation=options.continuation, ...
    modelIdentity=options.modelIdentity,checkpoint=options.checkpoint);
end
