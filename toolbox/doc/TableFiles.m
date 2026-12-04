function result = TableFiles(options)
%TABLEFILES Retain table identity and undefined observed orders on export.
%   R=TableFiles() constructs a small ordinary table and writes nothing.
%   R=TableFiles(outputDirectory=folder) writes CSV + primitive MAT record +
%   final completion manifest, then verifies exact recovery with readTables.
%   The explicit folder may be created; replacing files needs overwrite=true.
%
%   These are controlled demonstration values, not a PDE convergence claim.
%   The first order lacks a predecessor; the last involves zero error. Both
%   remain NaN with Defined=false and Finite=false, rather than becoming zero.
%   The owner supplies field/component/reference/norm identity in UserData;
%   writeTables preserves it without inferring scientific meaning from labels.
%
%   A readable CSV flattens column display. The accompanying primitive record
%   is authoritative for exact classes/shapes, complex/sparse/logical/text
%   columns, standard table properties and writeRecord-compatible UserData.
%   Opaque objects and custom properties require explicit conversion. A table
%   or nonempty scalar struct of tables is accepted; its input kind is restored.
%
%   writeTables(folder,tables,metadata=metadata,createDirectory=true) preflights
%   all target names and stages supported values before changing output files.
%   Individual files are committed separately; the directory is not a whole
%   transaction. The *_manifest.json completion marker is written last and
%   readTables verifies every member's byte count and SHA-256 before import.
%   Existing output requires overwrite=true. If a commit fails, inspect the
%   reported committed filenames; absence of a complete marker means incomplete
%   output. Table values are never changed by an export failure.
%
%   See also mdemat.utils.io.writeTables, mdemat.utils.io.readTables,
%   mdemat.utils.analyze.convergenceRates, mdemat.utils.io.writeRecord.
arguments
    options.outputDirectory (1, 1) string = ""
    options.overwrite (1, 1) logical = false
end
scales = [0.5; 0.25; 0.125];
errors = [0.25; 0.0625; 0];
rates = mdemat.utils.analyze.convergenceRates(scales, errors);
value = table(scales, errors, [NaN; rates.LocalRates], ...
    'VariableNames', {'Scale', 'L2Error', 'ObservedOrder'});
value.Properties.VariableUnits = {'m', '', ''};
value.Properties.UserData = struct('Field', 'u', 'ComponentIds', 1, ...
    'SpatialNorm', 'L2', 'ComponentNorm', 'none', 'Comparison', 'exact', ...
    'Reference', 'controlled demonstration values', ...
    'Defined', [false; rates.Defined], 'Finite', [false; rates.Finite]);
tables = struct('u_component_1', value);
metadata = struct('Study', 'guide/TableFiles', 'Scope', 'Export protocol demonstration');
result = struct('Tables', tables, 'Metadata', metadata, ...
    'Manifest', struct(), 'VerifiedRoundTrip', false);
if strlength(options.outputDirectory) > 0
    manifest = mdemat.utils.io.writeTables(options.outputDirectory, tables, ...
        prefix="precision", metadata=metadata, createDirectory=true, overwrite=options.overwrite);
    [restored, manifest] = mdemat.utils.io.readTables(manifest.ManifestFile);
    assert(isequaln(restored, tables) && isequaln(manifest.Metadata, metadata), ...
        'mdemat:guide:TableRoundTrip', 'Exported scientific table identity changed.');
    result.Tables = restored;
    result.Manifest = manifest;
    result.VerifiedRoundTrip = true;
end
end
