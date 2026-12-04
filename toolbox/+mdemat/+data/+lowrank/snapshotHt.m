function record = snapshotHt(tensor, options)
%SNAPSHOTHT Export a native hierarchical Tucker tensor as numeric values.
%   RECORD=snapshotHt(X,axes=names,provenance=source) preserves the native
%   ordered dimension tree, its mode-to-leaf map, leaf bases and transfers.
%   LeafBases and Transfers are node-indexed cells. A transfer has axes
%   (left-child rank,right-child rank,node rank); the root's last rank is 1.
%   Its contraction uses ordinary products, without conjugating leaf bases.
%   Shape and modeMetrics follow native mode order; modeOrder maps these
%   modes to the canonical physical names in axes. At least two explicit
%   modes are required, including singleton modes for native vector tensors.
%   The caller supplies verified Repository/Version/ArchiveSHA256/License.
%   maxBytes bounds numeric factor, tree, context and metric payload, not
%   whole-process peak memory. This entry never changes MATLAB paths.
arguments
    tensor
    options.axes cell = {}
    options.modeOrder (1, :) double = []
    options.modeMetrics cell = {}
    options.provenance (1, 1) struct = struct()
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
assert(isa(tensor, 'htensor'), 'mdemat:lowrank:InvalidHTTensor', ...
    'An explicitly loaded native htensor is required.');
% Read only native value properties. In particular, do not evaluate cached
% orthogonality claims or derived tree properties before validating the tree.
children = tensor.children;
dimToNode = tensor.dim2ind;
leafBases = tensor.U;
transfers = tensor.B;
modeStorage = whos('dimToNode');
assert(modeStorage.bytes <= options.maxBytes, 'mdemat:lowrank:HTBudgetExceeded', ...
    'HT mode-to-leaf metadata exceeds maxBytes.');
assert(iscell(leafBases) && isrow(leafBases) && ...
    isa(dimToNode, 'double') && isreal(dimToNode) && isrow(dimToNode) && ...
    all(isfinite(dimToNode)) && all(dimToNode >= 1 & ...
    dimToNode == fix(dimToNode) & dimToNode <= numel(leafBases)), ...
    'mdemat:lowrank:InvalidHTTensor', 'Native HT mode-to-leaf metadata is invalid.');
shape = cellfun('size', leafBases(dimToNode), 1);
dimension = numel(shape);
if isempty(options.modeOrder), options.modeOrder = 1:dimension; end
if isempty(options.modeMetrics), options.modeMetrics = cell(1, dimension); end
record = struct('Schema', 'MdeMat.htensor', 'Version', 1, 'Shape', shape, ...
    'Children', children, 'DimToNode', dimToNode, ...
    'LeafBases', {leafBases}, 'Transfers', {transfers}, ...
    'Axes', {reshape(options.axes, 1, [])}, 'ModeOrder', options.modeOrder, ...
    'ModeMetrics', {reshape(options.modeMetrics, 1, [])}, ...
    'Provenance', options.provenance);
validateHtRecord(record, options.maxBytes);
end
