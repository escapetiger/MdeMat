function validateTimeValue(time)
%VALIDATETIMEVALUE Validate the small ordinary time contract at boundaries.
names = {'Initial'; 'Final'; 'Now'; 'Next'; 'Count'};
if ~isstruct(time) || ~isscalar(time) || ~isequal(sort(fieldnames(time)), sort(names))
    error('mdemat:ode:InvalidTime', 'Time must contain exactly Initial, Final, Now, Next and Count.');
end
for index = 1:numel(names)
    value = time.(names{index});
    if ~isa(value, 'double') || ~isscalar(value) || ~isreal(value) || ~isfinite(value)
        error('mdemat:ode:InvalidTime', 'Each time field must be a finite real double scalar.');
    end
end
if time.Initial > time.Now || time.Now > time.Next || time.Next > time.Final || ...
        time.Count < 1 || time.Count ~= fix(time.Count) || time.Count > flintmax || ...
        (time.Count == 1 && time.Now ~= time.Initial) || ...
        (time.Count > 1 && time.Now <= time.Initial)
    error('mdemat:ode:InvalidTime', 'Time ordering or accepted-step count is invalid.');
end
end
