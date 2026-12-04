function record = snapshotTt(tensor, options)
%SNAPSHOTTT Export a native TT tensor into an explicit numeric value record.
%   RECORD=snapshotTt(T,axes=names,provenance=source,modeMetrics=M) records
%   cores in (r_left,n,r_right) order. Names identify physical modes in the
%   canonical mode order; modeOrder maps each core to that physical mode.
%   The caller supplies verified Repository/Commit/License provenance.
%   maxBytes bounds copied core+metric payload, not whole-process peak memory.
%   This optional entry never installs a backend or changes MATLAB paths.
arguments
    tensor
    options.axes cell = {}
    options.modeOrder (1, :) double = []
    options.modeMetrics cell = {}
    options.provenance (1, 1) struct = struct()
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
assert(isa(tensor, 'tt_tensor'), 'mdemat:lowrank:InvalidTTTensor', ...
    'An explicitly loaded native tt_tensor is required.');
dimension = tensor.d;
shape = tensor.n(:).';
ranks = tensor.r(:).';
pointers = tensor.ps(:).';
core = tensor.core;
valid = isa(dimension, 'double') && isscalar(dimension) && isfinite(dimension) && ...
    dimension >= 1 && dimension == fix(dimension) && ...
    numel(shape) == dimension && numel(ranks) == dimension+1 && ...
    numel(pointers) == dimension+1 && all(isfinite([shape, ranks, pointers])) && ...
    all([shape, ranks, pointers] == fix([shape, ranks, pointers])) && ...
    all([shape, ranks, pointers] > 0) && ranks(1) == 1 && ranks(end) == 1 && ...
    isnumeric(core) && ismember(class(core), {'single', 'double'}) && isvector(core) && ~issparse(core) && ...
    all(isfinite(core(:)));
assert(valid, 'mdemat:lowrank:InvalidTTTensor', 'Native TT dimensions or payload are invalid.');
expected = cumsum([1, shape.*ranks(1:end-1).*ranks(2:end)]);
assert(all(expected <= flintmax) && isequal(pointers, expected) && ...
    numel(core) == expected(end)-1, 'mdemat:lowrank:InvalidTTTensor', ...
    'Native TT rank chain, pointers and core length must agree.');
bytes = whos('core');
assert(bytes.bytes <= options.maxBytes, 'mdemat:lowrank:TTBudgetExceeded', ...
    'TT core payload exceeds maxBytes.');
cores = reshape(core2cell(tensor), 1, []);
if isempty(options.modeOrder), options.modeOrder = 1:dimension; end
if isempty(options.modeMetrics), options.modeMetrics = cell(1, dimension); end
record = struct('Schema', 'MdeMat.ttTensor', 'Version', 1, 'Shape', shape, ...
    'Cores', {cores}, 'Axes', {reshape(options.axes, 1, [])}, ...
    'ModeOrder', options.modeOrder, 'ModeMetrics', {reshape(options.modeMetrics, 1, [])}, ...
    'Provenance', options.provenance);
validateTtRecord(record, options.maxBytes);
end
