function [field,report,continuation] = evolveAdaptive(initial,rhs,interval,step,options)
%EVOLVEADAPTIVE One-shot convenience entry for LowRankIntegrator("adaptive").
%   Compression and scalar-moment bounds remain separate from time error.
arguments
    initial mdemat.data.lowrank.MatrixFactors
    rhs function_handle
    interval (1,2) double {mustBeReal,mustBeFinite}
    step (1,1) double {mustBeReal,mustBePositive,mustBeFinite}
    options.RelativeTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-8
    options.AbsoluteTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.MaxRank (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeInteger} = min(initial.Shape)
    options.leftMoment (:,1) double {mustBeFinite} = []
    options.rightMoment (:,1) double {mustBeFinite} = []
    options.preserveMoment (1,1) logical = false
    options.storeHistory (1,1) logical = true
    options.maxSteps (1,1) double = Inf
    options.observer = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.checkpoint = []
    options.continuation (1,1) struct = struct()
    options.modelIdentity (1,1) struct = struct()
end
integrator=mdemat.common.lowrank.EulerRetractionIntegrator( ...
    relativeTolerance=options.RelativeTolerance,absoluteTolerance=options.AbsoluteTolerance, ...
    maxRank=options.MaxRank,leftMoment=options.leftMoment,rightMoment=options.rightMoment, ...
    preserveMoment=options.preserveMoment,storeHistory=options.storeHistory);
[field,report,continuation]=integrator.solve(rhs,initial,interval,dt=step, ...
    maxSteps=options.maxSteps,observer=options.observer,runtime=options.runtime, ...
    checkpoint=options.checkpoint,continuation=options.continuation,modelIdentity=options.modelIdentity);
end
