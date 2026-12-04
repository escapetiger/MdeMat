function layout = blockLayout(names, shapes)
%BLOCKLAYOUT Describe explicitly ordered column-major coefficient blocks.
%   L = blockLayout(NAMES,SHAPES) returns ordinary Names (string row) and
%   Shapes (cell row). pack(X)=[X1(:);...;XK(:)] uses offset sum_{l<k} numel(Xl).
%   Sizes and offsets derive from Shapes and are not independently writable
%   record fields. The numerical owner selects fields; derived diagnostics or
%   constraint multipliers are never inferred from struct field order.
%   Parameter count does not prove physical-basis independence or free rank.
%
%   Scalar shapes are canonicalized to [n,1]; trailing singleton axes in an
%   explicit shape are retained. Empty layout and zero-size blocks are valid.
%   The record does not convert coefficient numeric types or sparse storage.
arguments
    names string
    shapes cell
end
if (~isempty(names) && ~isvector(names)) || (~isempty(shapes) && ~isvector(shapes)) || ...
        numel(names) ~= numel(shapes) || any(ismissing(names) | strlength(names) == 0, 'all') || ...
        numel(unique(names)) ~= numel(names)
    error('mdemat:index:BlockLayout', 'Supply unique ordered names and one shape per block.');
end
names = reshape(names, 1, []);
shapes = reshape(shapes, 1, []);
total = 0;
for k = 1:numel(shapes)
    shape = shapes{k};
    if ~isnumeric(shape) || ~isreal(shape) || isempty(shape) || ~isvector(shape) || ...
            any(~isfinite(shape) | shape < 0 | shape > flintmax | shape ~= fix(shape), 'all')
        error('mdemat:index:BlockShape', 'Block dimensions must be finite exact nonnegative integers.');
    end
    shape = double(shape(:).');
    if isscalar(shape), shape = [shape, 1]; end
    count = 0;
    if all(shape > 0)
        count = 1;
        for j = 1:numel(shape)
            if count > flintmax / shape(j)
                error('mdemat:index:Capacity', 'Block size exceeds exact integer capacity.');
            end
            count = count * shape(j);
        end
    end
    if total > flintmax - count
        error('mdemat:index:Capacity', 'Packed size exceeds exact integer capacity.');
    end
    total = total + count;
    shapes{k} = shape;
end
layout = struct('Names', names, 'Shapes', {shapes});
end
