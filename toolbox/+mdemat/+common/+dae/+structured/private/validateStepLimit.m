function validateStepLimit(limit)
%VALIDATESTEPLIMIT A finite nonnegative integer or explicit unlimited +Inf.
if ~(isnumeric(limit) && isreal(limit) && isscalar(limit) && ...
        ((isfinite(limit) && limit >= 0 && limit == fix(limit)) || limit == Inf))
    error('mdemat:ode:InvalidStepLimit', 'maxSteps must be a nonnegative integer or Inf.');
end
end
