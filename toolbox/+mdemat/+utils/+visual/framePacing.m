function state=framePacing(seconds,interval,fraction,previous)
%FRAMEPACING Schedule a real update without treating cold setup as warm work.
%   INTERVAL is the requested minimum time between frame starts. FRACTION is
%   the target long-run fraction spent sampling or rendering in this process.
%   The first update records cold setup separately and permits one warm
%   probe after INTERVAL seconds. Later costs use an exponential mean with
%   weight 1/4; quiet time is max(0,INTERVAL-cost,mean*(1/FRACTION-1)).
%   This is pacing advice, not a hard bound for startup, spikes or final
%   frames. It never delays numerical time or manufactures intermediate data.
arguments
    seconds (1,1) double {mustBeNonnegative,mustBeFinite}
    interval (1,1) double {mustBePositive,mustBeFinite}
    fraction (1,1) double {mustBePositive,mustBeFinite,mustBeLessThanOrEqual(fraction,1)}
    previous (1,1) struct = struct()
end
if isempty(fieldnames(previous))
    state=struct('Updates',1,'ColdSeconds',seconds,'WarmSamples',0, ...
        'SmoothedSeconds',0,'QuietSeconds',interval, ...
        'TargetIntervalSeconds',interval,'TargetFraction',fraction);
    return;
end
required={'Updates','ColdSeconds','WarmSamples','SmoothedSeconds'};
assert(all(isfield(previous,required)), ...
    'mdemat:visual:FramePacing','Supply the previous framePacing record.');
state=previous;state.Updates=state.Updates+1;
if state.WarmSamples==0,state.SmoothedSeconds=seconds;
else,state.SmoothedSeconds=.25*seconds+.75*state.SmoothedSeconds;end
state.WarmSamples=state.WarmSamples+1;
state.TargetIntervalSeconds=interval;state.TargetFraction=fraction;
state.QuietSeconds=max([0,interval-seconds,state.SmoothedSeconds*(1/fraction-1)]);
end
