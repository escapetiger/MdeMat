function [tensor, context] = restoreTt(record, options)
%RESTORETT Validate a numeric TT record, then use an explicit native importer.
%   [T,CONTEXT]=restoreTt(RECORD) checks every mode, rank/core axis, endpoint,
%   physical-mode permutation, product metric and source identity before the
%   allowlisted cell2core(tt_tensor(),cores) call. No saved class name executes.
%   An absent optional backend is an error; there is no dense fallback.
arguments
    record
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
validateTtRecord(record, options.maxBytes);
assert(~isempty(which('tt_tensor')), 'mdemat:lowrank:MissingTTBackend', ...
    'Explicitly load the reviewed TT backend before restoring a TT record.');
tensor = cell2core(tt_tensor(), record.Cores);
context = struct('Axes', {record.Axes}, 'ModeOrder', record.ModeOrder, ...
    'ModeMetrics', {record.ModeMetrics}, 'Provenance', record.Provenance);
end
