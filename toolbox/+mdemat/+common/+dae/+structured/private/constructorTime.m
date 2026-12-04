function time = constructorTime(horizon)
%CONSTRUCTORTIME Normalize scalar final time or explicit physical interval.
if isscalar(horizon)
    time = mdemat.common.execution.timeData(horizon);
elseif numel(horizon) == 2
    time = mdemat.common.execution.timeData(horizon(2), initial=horizon(1));
else
    error('mdemat:ode:TimeInterval', 'Supply a final time or a two-endpoint interval.');
end
end
