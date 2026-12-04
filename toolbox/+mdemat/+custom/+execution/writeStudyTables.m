function manifest = writeStudyTables(directory, tables, options)
%WRITESTUDYTABLES Export assessment tables with separate study/runtime metadata.
%   This bridge knows no spatial basis and does not recompute scientific
%   quantities. RunReport remains metadata beside the table collection.
arguments
    directory {mustBeTextScalar}
    tables
    options.prefix (1, 1) string = "assessment"
    options.report (1, 1) struct = struct()
    options.metadata (1, 1) struct = struct()
    options.overwrite (1, 1) logical = false
end
if isempty(tables) || isstruct(tables) && isempty(fieldnames(tables))
    manifest = struct('Status', 'SKIPPED', 'Reason', 'No assessment tables were requested.');
    return;
end
metadata = options.metadata;
metadata.RunReport = options.report;
manifest = mdemat.utils.io.writeTables(directory, tables, prefix=options.prefix, ...
    metadata=metadata, overwrite=options.overwrite, createDirectory=true);
end
