function [solution,report,continuation]=solveConservationLaw(problem,space,interval,options)
%SOLVECONSERVATIONLAW Run the concrete conservative DG application owner.
%   Defaults to the actual SSPRK3 method and Rusanov numerical flux. For
%   algorithm-stage specialization, construct/derive ConservationLawSolver.
arguments
    problem (1,1) struct
    space (1,1) mdemat.common.fem.Space
    interval (1,2) double {mustBeReal,mustBeFinite}
    options.dt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.integrator (1,1) mdemat.common.ode.OdeIntegrator = mdemat.common.ode.Ssprk3Integrator()
    options.numericalFlux (1,1) mdemat.custom.dg.NumericalFlux = mdemat.custom.dg.RusanovFlux()
    options.cfl = []
    options.quadratureDegree = []
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 128*1024^2
    options.history (1,1) logical = false
    options.maxHistory (1,1) double {mustBeNonnegative} = Inf
    options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
    options.continuation (1,1) struct = struct()
    options.modelIdentity (1,1) struct = struct()
    options.observer = []
    options.sample = []
    options.checkpoint = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
end
owner=mdemat.application.hyperbolic.ConservationLawSolver(space,options.integrator, ...
    numericalFlux=options.numericalFlux,quadratureDegree=options.quadratureDegree,maxBytes=options.maxBytes);
[solution,report,continuation]=owner.solve(problem,interval,dt=options.dt,cfl=options.cfl, ...
    history=options.history,maxHistory=options.maxHistory,maxAcceptedSteps=options.maxAcceptedSteps, ...
    continuation=options.continuation,modelIdentity=options.modelIdentity,observer=options.observer, ...
    sample=options.sample,checkpoint=options.checkpoint,runtime=options.runtime);
end
