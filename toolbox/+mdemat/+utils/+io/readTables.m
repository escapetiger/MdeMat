function [tables, manifest] = readTables(manifestFile, options)
%READTABLES Reconstruct supported tables from a completed primitive export.
%   [T,M]=readTables(FILE) verifies every payload file identity, validates the
%   fixed primitive table schema, then builds native MATLAB tables. CSVs are
%   human-readable views; no types or scientific metadata are inferred from
%   CSV text and no saved class name, expression or constructor is evaluated.
arguments
    manifestFile {mustBeTextScalar, mustBeFile}
    options.limits (1, 1) struct = struct()
end
effectiveLimits = recordLimits(options.limits);
manifestFile = char(manifestFile);
manifest = mdemat.utils.io.readRecord(manifestFile, limits=options.limits);
expected = {'Schema','Version','Status','Tables','RecordFile','Files','Metadata','CsvScope'};
if ~isstruct(manifest) || ~isscalar(manifest) || ...
        ~isequal(sort(fieldnames(manifest)), sort(expected(:))) || ...
        ~isequal(manifest.Schema, 'MdeMat.tableExport') || ~isequal(manifest.Version, 1) || ...
        ~isequal(manifest.Status, 'COMPLETE') || ~isstruct(manifest.Files) || ...
        ~isstruct(manifest.Tables) || ~isstruct(manifest.Metadata) || ~isscalar(manifest.Metadata)
    invalid('Unsupported or incomplete table export manifest.');
end
folder = fileparts(manifestFile);
if isempty(folder), folder = pwd; end
if ~safeName(manifest.RecordFile) || ~endsWith(manifest.RecordFile, '.mat'), invalid('Invalid table-record basename.'); end
listed = cell(1, numel(manifest.Files));
for index = 1:numel(manifest.Files)
    item = manifest.Files(index);
    if ~isequal(sort(fieldnames(item)), sort({'Name';'Role';'Bytes';'SHA256'})) || ...
            ~safeName(item.Name) || ~ischar(item.Role) || ~isrow(item.Role) || ...
            ~ismember(item.Role, {'csv','primitive-tables'}) || ...
            ~isa(item.Bytes, 'double') || ~isscalar(item.Bytes) || ~isfinite(item.Bytes) || ...
            item.Bytes < 0 || item.Bytes ~= fix(item.Bytes) || ...
            ~ischar(item.SHA256) || isempty(regexp(item.SHA256, '^[0-9a-f]{64}$', 'once'))
        invalid('Invalid exported file descriptor.');
    end
    if item.Bytes > effectiveLimits.MaxFileBytes
        error('mdemat:io:ResourceLimit', 'An exported file exceeds the byte budget.');
    end
    listed{index} = item.Name;
    file = fullfile(folder, item.Name);
    listing = dir(file);
    if ~isscalar(listing) || listing.isdir || listing.bytes ~= item.Bytes || ...
            ~strcmp(fileDigest(file), item.SHA256)
        error('mdemat:io:TableExportIdentity', 'Exported file identity changed: %s.', file);
    end
end
if numel(unique(listed)) ~= numel(listed) || ...
        ~any(strcmp(listed, manifest.RecordFile)) || numel(manifest.Tables)+1 ~= numel(listed)
    invalid('Exported file membership is inconsistent.');
end
recordFiles = strcmp({manifest.Files.Role}, 'primitive-tables');
if nnz(recordFiles) ~= 1 || ~strcmp(manifest.Files(recordFiles).Name, manifest.RecordFile)
    invalid('Exactly one primitive table record is required.');
end
for index = 1:numel(manifest.Tables)
    item = manifest.Tables(index);
    if ~isequal(sort(fieldnames(item)), {'CsvFile';'Name'}) || ...
            ~ischar(item.Name) || ~isrow(item.Name) || isempty(item.Name) || ...
            ~safeName(item.CsvFile) || ~endsWith(item.CsvFile, '.csv') || ~any(strcmp(listed, item.CsvFile))
        invalid('Invalid table-to-CSV mapping.');
    end
end
csvFiles = {manifest.Tables.CsvFile};
if numel(unique(csvFiles)) ~= numel(csvFiles) || ...
        ~isequal(sort(csvFiles), sort({manifest.Files(~recordFiles).Name}))
    invalid('CSV membership must agree with the table identities.');
end
content = mdemat.utils.io.readRecord(fullfile(folder, manifest.RecordFile), limits=options.limits);
if ~isstruct(content) || ~isscalar(content) || ...
        ~isequal(sort(fieldnames(content)), {'Metadata';'Tables'}) || ...
        ~isequaln(content.Metadata, manifest.Metadata)
    invalid('Table record and manifest metadata disagree.');
end
payload = content.Tables;
if ~isstruct(payload) || ~isscalar(payload) || ...
        ~isequal(sort(fieldnames(payload)), {'InputKind';'Names';'Schema';'Tables';'Version'}) || ...
        ~isequal(payload.Schema, 'MdeMat.tables') || ~isequal(payload.Version, 1) || ...
        ~ischar(payload.InputKind) || ~isrow(payload.InputKind) || ...
        ~ismember(payload.InputKind, {'table','struct'}) || ~iscellstr(payload.Names) || ...
        ~isrow(payload.Names) || ~iscell(payload.Tables) || ~isrow(payload.Tables) || ...
        numel(payload.Names) ~= numel(payload.Tables) || isempty(payload.Names) || ...
        numel(unique(payload.Names)) ~= numel(payload.Names) || ...
        ~isequal(payload.Names, {manifest.Tables.Name})
    invalid('Invalid primitive table collection.');
end
values = cell(1, numel(payload.Tables));
for index = 1:numel(values)
    values{index} = restoreTable(payload.Tables{index}, payload.Names{index});
end
if strcmp(payload.InputKind, 'table')
    if numel(values) ~= 1 || ~strcmp(payload.Names{1}, 'Table')
        invalid('A single table export requires its canonical table identity.');
    end
    tables = values{1};
else
    if ~all(cellfun(@isvarname, payload.Names)), invalid('Invalid named-table keys.'); end
    tables = cell2struct(values, payload.Names, 2);
end
manifest.ManifestFile = manifestFile;
end

function value = restoreTable(record, name)
if ~isstruct(record) || ~isscalar(record) || ...
        ~isequal(sort(fieldnames(record)), {'Columns';'Height';'Name';'Properties';'VariableNames'}) || ...
        ~isequal(record.Name, name) || ~isa(record.Height, 'double') || ...
        ~isscalar(record.Height) || ~isfinite(record.Height) || ...
        record.Height < 0 || record.Height ~= fix(record.Height) || ...
        ~iscellstr(record.VariableNames) || ~isrow(record.VariableNames) || ...
        ~iscell(record.Columns) || ~isrow(record.Columns) || ...
        numel(record.Columns) ~= numel(record.VariableNames) || ...
        numel(unique(record.VariableNames)) ~= numel(record.VariableNames)
    invalid('Invalid primitive table dimensions or variable names.');
end
for index = 1:numel(record.Columns)
    column = record.Columns{index};
    valid = isnumeric(column) || islogical(column) || ischar(column) || isstring(column) || ...
        iscell(column) && all(cellfun(@isTextCell, column(:)));
    if ~valid || size(column, 1) ~= record.Height
        invalid('Table columns must have the declared height and supported primitive types.');
    end
end
properties = record.Properties;
if ~isstruct(properties) || ~isscalar(properties) || ...
        ~isequal(sort(fieldnames(properties)), ...
        sort({'Description';'VariableDescriptions';'VariableUnits';'DimensionNames';'RowNames';'UserData'}))
    invalid('Invalid standard table metadata.');
end
try
    if isempty(record.Columns)
        value = table('Size', [record.Height, 0], 'VariableTypes', {});
    else
        value = table(record.Columns{:}, 'VariableNames', record.VariableNames);
    end
    value.Properties.Description = properties.Description;
    value.Properties.VariableDescriptions = properties.VariableDescriptions;
    value.Properties.VariableUnits = properties.VariableUnits;
    value.Properties.DimensionNames = properties.DimensionNames;
    value.Properties.RowNames = properties.RowNames;
    value.Properties.UserData = properties.UserData;
catch exception
    failure = MException('mdemat:io:InvalidTableExport', 'Native table metadata does not match its columns.');
    throwAsCaller(addCause(failure, exception));
end
end

function valid = safeName(name)
valid = ischar(name) && isrow(name) && ...
    ~isempty(regexp(name, '^[A-Za-z][A-Za-z0-9_.+-]*\.(csv|mat)$', 'once')) && ...
    ~contains(name, '..');
end

function valid = isTextCell(value)
valid = ischar(value) && (isrow(value) || isempty(value)) || isstring(value) && isscalar(value);
end

function digestText = fileDigest(file)
handle = fopen(file, 'rb');
if handle < 0, error('mdemat:io:TableExportIdentity', 'Cannot read exported file %s.', file); end
cleanup = onCleanup(@() fclose(handle));
digest = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(handle, 2^20, '*uint8');
    if isempty(bytes), break; end
    digest.update(bytes);
end
raw = reshape(typecast(digest.digest(), 'uint8'), 1, []);
digestText = reshape(lower(dec2hex(raw, 2)).', 1, []);
end

function invalid(message)
error('mdemat:io:InvalidTableExport', '%s', message);
end
