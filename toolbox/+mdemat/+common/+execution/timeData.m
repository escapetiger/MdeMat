function time = timeData(final, options)
%TIMEDATA Create an unprepared, ordinary time value.
%   TIME = timeData(FINAL, initial=INITIAL) describes an interval and its
%   accepted boundary. Initial=Now=Next, Count=1; Count-1 is the number of
%   committed steps. A singleton interval is already complete. Static time
%   nodes remain an ordinary strictly increasing vector owned by the caller.
%   Preparation and commitment are pure operations; method history is not
%   part of this value.
arguments
    final (1, 1) double {mustBeReal, mustBeFinite}
    options.initial (1, 1) double {mustBeReal, mustBeFinite} = 0
end
if final < options.initial
    error('mdemat:ode:TimeInterval', 'Final time must not precede initial time.');
end
time = struct('Initial', options.initial, 'Final', final, 'Now', options.initial, ...
    'Next', options.initial, 'Count', 1);
end
