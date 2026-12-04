function prepared = prepareTime(time, step)
%PREPARETIME Prepare a finite, representable positive step without committing.
%   The endpoint is clipped to Final. Re-preparation replaces the pending
%   endpoint and leaves Now and Count unchanged. A positive STEP for which
%   Now+STEP==Now is rejected instead of allowing a nonterminating loop.
arguments
    time (1, 1) struct
    step (1, 1) double {mustBeReal, mustBePositive, mustBeFinite}
end
mdemat.common.execution.validateTimeValue(time);
if time.Now >= time.Final
    error('mdemat:ode:TimeExhausted', 'Cannot prepare a completed interval.');
end
remaining = time.Final-time.Now;
if step >= remaining
    next = time.Final;
else
    next = time.Now+step;
end
if ~isfinite(next) || next <= time.Now || next > time.Final
    error('mdemat:ode:NoTimeProgress', 'The requested step has no finite representable advance.');
end
prepared = time;
prepared.Next = next;
end
