function [field,report,continuation] = evolveFixedRank(initial,rhs,interval,step,options)
%EVOLVEFIXEDRANK One-shot convenience entry for LowRankIntegrator("fixed").
%   The object owns the accepted factors, clock and single numerical path.
arguments
    initial mdemat.data.lowrank.MatrixFactors
    rhs function_handle
    interval (1,2) double {mustBeReal,mustBeFinite}
    step (1,1) double {mustBeReal,mustBePositive,mustBeFinite}
    options.maxSteps (1,1) double = Inf
    options.observer = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.checkpoint = []
    options.continuation (1,1) struct = struct()
    options.modelIdentity (1,1) struct = struct()
end
if interval(2)<interval(1)||initial.Rank==0
    error('mdemat:ode:FactorInitialState','Require an ordered interval and positive representation rank.');
end
integrator=mdemat.common.lowrank.KslIntegrator();
[field,report,continuation]=integrator.solve(rhs,initial,interval,dt=step, ...
    maxSteps=options.maxSteps,observer=options.observer,runtime=options.runtime, ...
    checkpoint=options.checkpoint,continuation=options.continuation,modelIdentity=options.modelIdentity);
end
