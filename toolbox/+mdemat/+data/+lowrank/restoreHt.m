function [tensor, context] = restoreHt(record, options)
%RESTOREHT Validate a numeric HT record, then use the reviewed native import.
%   [X,CONTEXT]=restoreHt(RECORD) checks the ordered tree, mode-to-leaf map,
%   leaf and transfer dimensions, axes, metrics, source identity and budget.
%   Import uses htensor(children,dim2ind,U,B,false): an untrusted saved
%   orthogonality flag or class name never controls construction. The native
%   tensor represents the same values without assuming orthonormal bases.
%   This entry requires an explicitly loaded backend and never changes paths
%   or falls back to a dense representation.
arguments
    record
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
validateHtRecord(record, options.maxBytes);
assert(~isempty(which('htensor')), 'mdemat:lowrank:MissingHTBackend', ...
    'Explicitly load the reviewed HT backend before restoring an HT record.');
tensor = htensor(record.Children, record.DimToNode, ...
    record.LeafBases, record.Transfers, false);
context = struct('Axes', {record.Axes}, 'ModeOrder', record.ModeOrder, ...
    'ModeMetrics', {record.ModeMetrics}, 'Provenance', record.Provenance);
end
