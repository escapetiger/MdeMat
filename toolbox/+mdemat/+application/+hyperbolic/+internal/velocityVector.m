function velocity = velocityVector(value, dimensions)
%VELOCITYVECTOR One finite constant velocity entry per physical dimension.
if ~isnumeric(value) || ~isreal(value) || ~isvector(value) || isempty(value) || any(~isfinite(value),'all')
    error('mdemat:hyperbolic:VelocityShape','Velocity must be a finite real vector.');
end
velocity = value(:);
if numel(velocity) ~= dimensions
    if isscalar(velocity) && velocity == 0, velocity = zeros(dimensions,1);
    else, error('mdemat:hyperbolic:VelocityShape','Velocity needs one entry per spatial dimension.');
    end
end
end
