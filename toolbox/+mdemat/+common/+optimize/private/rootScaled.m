function result = rootScaled(vector,scale,operation)
%ROOTSCALED Materialize a required work vector with explicit range checks.
factor = cast(scale,'like',vector);
if any(~isfinite(factor) | factor <= 0)
    error('mdemat:optimize:ScalingRange','A required scale is outside the working floating range.');
end
if nargin < 3 || operation == "divide", result = vector./factor; else, result = vector.*factor; end
if any(~isfinite(result)) || any(vector ~= 0 & result == 0)
    error('mdemat:optimize:ScalingRange','The requested work coordinate is outside the working floating range.');
end
end
