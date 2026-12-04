function values = boundaryValues(callback, points, time)
%BOUNDARYVALUES Normalize explicit x, x/t and retained named-time callbacks.
if isnumeric(callback)
    if ~isscalar(callback) || ~isfinite(callback)
        error('mdemat:solver:BoundaryValue','A numeric Dirichlet field must be a finite scalar.');
    end
    values = callback*ones(1,size(points,2));
elseif isa(callback,'function_handle')
    count = nargin(callback);
    if count == 1, values = callback(points);
    elseif count == 2, values = callback(points,time);
    else, values = callback(points,'t',time);
    end
else
    error('mdemat:solver:BoundaryValue','Supply a finite scalar or an explicit boundary callback.');
end
if ~isnumeric(values) || any(~isfinite(values),'all')
    error('mdemat:solver:BoundaryValue','Boundary values must be finite numeric samples.');
end
end
