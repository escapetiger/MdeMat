function data = fieldSamples(values, componentIds, options)
%FIELDSAMPLES Ordered labelled sample values without numerical or graphics state.
%   S = fieldSamples(V,IDS,coordinates=X) stores V (components-by-points),
%   unique positive component IDs, and finite real X (dc-by-points).
%   S = fieldSamples(V,IDS,axes={X1,...,Xd}) uses ndgrid column-major order
%   without expanding coordinates. Exactly one coordinate representation is
%   required. Axis order is preserved; drawing/interpolation owners may impose
%   stricter monotonicity. Equal coordinates can carry different DG traces.
%
%   Optional elementIds/traceIds label individual sample columns. Connectivity
%   references sample columns, not mesh vertex IDs; its geometric meaning is
%   supplied by the consumer. NaN can encode missing values; the owner declares
%   its partial domain and nonfinite/complex-value policy. Ordinary structs
%   remain mutable: revalidate external records at their consumption boundary.
%
%   See also mdemat.data.sample.quadratureData.
arguments
    values {mustBeNumeric}
    componentIds {mustBeNumeric} = 1:size(values, 1)
    options.coordinates {mustBeNumeric}
    options.axes cell
    options.elementIds {mustBeNumeric}
    options.traceIds {mustBeNumeric}
    options.connectivity {mustBeNumeric}
end
if ~ismatrix(values) || ~isreal(componentIds) || ...
        (~isempty(componentIds) && ~isvector(componentIds)) || ...
        any(~isfinite(componentIds) | componentIds < 1 | componentIds ~= fix(componentIds), 'all') || ...
        numel(componentIds) ~= size(values, 1) || numel(unique(componentIds)) ~= numel(componentIds)
    error('mdemat:sample:FieldShape', 'Supply components-by-points values with unique component IDs.');
end
hasCoordinates = isfield(options, 'coordinates');
hasAxes = isfield(options, 'axes');
if hasCoordinates == hasAxes
    error('mdemat:sample:Coordinates', 'Supply exactly one of coordinates or axes.');
end
n = size(values, 2);
data = struct('Values', values, 'ComponentIds', reshape(componentIds, 1, []));
if hasCoordinates
    x = options.coordinates;
    if ~ismatrix(x) || ~isreal(x) || any(~isfinite(x), 'all') || ...
            size(x, 2) ~= n || (n > 0 && size(x, 1) == 0)
        error('mdemat:sample:Coordinates', 'Coordinates must be finite real dc-by-points values.');
    end
    data.Coordinates = x;
else
    axes = options.axes;
    if isempty(axes) || ~isvector(axes)
        error('mdemat:sample:Axes', 'Supply a nonempty cell vector of finite real axes.');
    end
    axes = reshape(axes, 1, []);
    counts = zeros(1, numel(axes));
    for k = 1:numel(axes)
        x = axes{k};
        if ~isnumeric(x) || ~isreal(x) || (~isempty(x) && ~isvector(x)) || ...
                any(~isfinite(x), 'all')
            error('mdemat:sample:Axes', 'Each axis must be a finite real vector.');
        end
        axes{k} = reshape(x, 1, []);
        counts(k) = numel(x);
    end
    count = 0;
    if all(counts > 0)
        count = 1;
        for k = 1:numel(counts)
            if count > flintmax / counts(k)
                error('mdemat:sample:Capacity', 'Tensor point count exceeds exact integer capacity.');
            end
            count = count * counts(k);
        end
    end
    if count ~= n
        error('mdemat:sample:FieldShape', 'Axis product must match the number of sample columns.');
    end
    data.Axes = axes;
end
for pair = {'elementIds', 'ElementIds'; 'traceIds', 'TraceIds'}.'
    if ~isfield(options, pair{1}), continue; end
    ids = options.(pair{1});
    if ~isreal(ids) || (~isempty(ids) && ~isvector(ids)) || numel(ids) ~= n || ...
            any(~isfinite(ids) | ids < 1 | ids ~= fix(ids), 'all')
        error('mdemat:sample:PointIds', 'Source labels require one positive integer per sample column.');
    end
    data.(pair{2}) = reshape(ids, 1, []);
end
if isfield(options, 'connectivity')
    edges = options.connectivity;
    if ~ismatrix(edges) || ~isreal(edges) || ...
            any(~isfinite(edges) | edges < 1 | edges > n | edges ~= fix(edges), 'all')
        error('mdemat:sample:Connectivity', 'Connectivity must reference existing sample columns.');
    end
    data.Connectivity = edges;
end
end
