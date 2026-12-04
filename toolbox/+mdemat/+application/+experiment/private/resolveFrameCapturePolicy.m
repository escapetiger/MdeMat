function [policy,options]=resolveFrameCapturePolicy(parameters,options)
%RESOLVEFRAMECAPTUREPOLICY Bind public observation nodes to internal transport.
% Empty plotTimes/plotInterval select continuous observation. Explicit low-level
% execution settings remain available, but cannot contradict nonempty public
% nodes. No policy changes a numerical step or the accepted clock.
mode="realtime";times=[];
if isfield(options,'visualizationMode'),mode=string(options.visualizationMode);end
if isfield(options,'visualizationTimes'),times=options.visualizationTimes;end
plan=mdemat.application.experiment.observationPlan(parameters);
if plan.Mode=="timeNodes"
    nodes=plan.RequestedTimes;
    assert(~isfield(options,'visualizationMode')||mode=="timeNodes", ...
        'mdemat:experiment:ObservationConflict', ...
        'Internal visualizationMode contradicts the public observation schedule.');
    assert(~isfield(options,'visualizationTimes')||isequal(reshape(times,1,[]),nodes), ...
        'mdemat:experiment:ObservationConflict', ...
        'Internal visualizationTimes contradicts the public observation schedule.');
    mode="timeNodes";times=nodes;
end
policy=frameCapturePolicy(mode,times);
options.visualizationMode=policy.Mode;options.visualizationTimes=policy.RequestedTimes;
end
