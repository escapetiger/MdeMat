function committed = commitTime(time)
%COMMITTIME Commit an already prepared endpoint after a successful step.
%   No step is inferred from method history. Failure leaves the input value
%   unchanged. The returned value has Next=Now, requiring explicit preparation
%   before the following numerical step; reaching Final completes immediately.
arguments
    time (1, 1) struct
end
mdemat.common.execution.validateTimeValue(time);
if time.Now >= time.Final
    error('mdemat:ode:TimeExhausted', 'Cannot advance a completed interval.');
end
if time.Next <= time.Now
    error('mdemat:ode:UnpreparedTimeStep', 'Prepare a positive time step before committing.');
end
if time.Count >= flintmax
    error('mdemat:ode:TimeCountOverflow', 'The accepted-step count is no longer exactly representable.');
end
committed = time;
committed.Now = time.Next;
committed.Next = committed.Now;
committed.Count = time.Count+1;
end
