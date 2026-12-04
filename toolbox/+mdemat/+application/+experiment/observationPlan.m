function plan=observationPlan(options)
%OBSERVATIONPLAN Resolve display times without changing numerical time steps.
%   plotTimes lists explicit nodes. plotInterval requests 0, Delta t, ...,
%   with the final time appended when necessary. Both empty select continuous
%   preview. This small value record is shared by CLI, GUI and worker capture.
%   Nodes beyond T remain explicit unreached requests; they never extend T.
arguments
    options (1,1) struct
end
interval=[];hasTime=isfield(options,'finalTime')&&~isempty(options.finalTime);
if hasTime
    finalTime=options.finalTime;
    require(isnumeric(finalTime)&&isreal(finalTime)&&isscalar(finalTime)&& ...
        isfinite(finalTime)&&finalTime>=0,'Simulation time T must be finite and nonnegative.');
    interval=[0,double(finalTime)];
end
times=[];spacing=[];
if isfield(options,'plotTimes'),times=options.plotTimes;end
if isfield(options,'plotInterval'),spacing=options.plotInterval;end
require(isnumeric(times)&&isreal(times)&&(isempty(times)||isvector(times))&& ...
    all(isfinite(times),'all')&&all(times>=0,'all')&&all(diff(times(:))>0), ...
    'plotTimes must be increasing, finite, nonnegative observation times.');
require(isnumeric(spacing)&&isreal(spacing)&&(isempty(spacing)|| ...
    isscalar(spacing)&&isfinite(spacing)&&spacing>0), ...
    'plotInterval must be one positive finite time interval, or [].');
assert(isempty(times)||isempty(spacing),'mdemat:example:ObservationConflict', ...
    'Choose plotInterval or plotTimes; clear the other with [].');
selection="continuous";
if ~isempty(spacing)
    require(hasTime,'plotInterval requires the simulation finalTime.');
    selection="interval";spacing=double(spacing);finalTime=interval(2);
    % Bound the count before allocating, including division overflow. This
    % is the existing retained-frame limit, not a numerical step-size limit.
    count=floor(finalTime/spacing);
    boundedCount(isfinite(count)&&count<=511);
    times=(0:count)*spacing;
    % A rounded quotient may put only the last product just beyond T;
    % clamp it before subtraction, including overflow near realmax.
    times(end)=min(times(end),finalTime);
    tolerance=32*eps(finalTime);
    if finalTime==0||count>0&&abs(times(end)-finalTime)<=tolerance
        times(end)=finalTime;
    else
        times(end+1)=finalTime;
    end
elseif ~isempty(times)
    selection="times";
end
boundedCount(numel(times)<=512);
times=reshape(double(times),1,[]);unreached=[];
if hasTime&&~isempty(times)
    tolerance=32*eps(max(abs(times),interval(2)));
    reached=times<=interval(2)|(times>0&interval(2)>0&times-interval(2)<=tolerance);
    unreached=times(~reached);
end
mode="realtime";if ~isempty(times),mode="timeNodes";end
plan=struct('Mode',mode,'Selection',selection,'HasTime',hasTime, ...
    'Interval',interval,'PlotInterval',spacing,'RequestedTimes',times, ...
    'NodeCount',numel(times),'UnreachedTimes',unreached);
end

function require(condition,message)
if ~condition,error('mdemat:example:PlotTimes','%s',message);end
end
function boundedCount(condition)
assert(condition,'mdemat:example:ObservationLimit', ...
    'At most 512 observation times can be retained. Increase plotInterval or use fewer plotTimes.');
end
