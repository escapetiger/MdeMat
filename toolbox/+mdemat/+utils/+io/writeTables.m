function manifest = writeTables(directory, tables, options)
%WRITETABLES Export readable CSVs and exact primitive table records together.
%   M=writeTables(DIRECTORY,TABLES) accepts one table or a scalar struct of
%   tables. Each CSV is a display view; the accompanying MAT record retains
%   column classes/shapes, complex/sparse values and standard table metadata.
%   The final *_manifest.json records file identities and is committed last.
%   readTables(M.ManifestFile) reconstructs the supported tables exactly.
%
%   Numeric/logical/char/string and text-cell columns are supported. Custom
%   properties and opaque/object columns are rejected before target files
%   change. UserData and metadata must be writeRecord-compatible plain values.
%   Existing destinations require overwrite=true; directory creation is
%   explicit. Files are staged and individually moved with exclusive semantics;
%   the whole directory is not a transaction. Failure reports committed files.
arguments
    directory {mustBeTextScalar}
    tables
    options.prefix (1, 1) string = "assessment"
    options.metadata (1, 1) struct = struct()
    options.overwrite (1, 1) logical = false
    options.createDirectory (1, 1) logical = false
    options.maxCsvElements (1, 1) double {mustBePositive, mustBeInteger, mustBeFinite} = 1e7
    options.limits (1, 1) struct = struct()
end
if ismissing(string(directory)) || strlength(directory) == 0
    error('mdemat:io:DirectoryNotFound', 'Supply an explicit output directory.');
end
prefix = char(options.prefix);
if isempty(regexp(prefix, '^[A-Za-z][A-Za-z0-9_.+-]{0,95}$', 'once')) || contains(prefix, '..')
    error('mdemat:io:InvalidTablePrefix', 'prefix must be a safe ASCII file basename.');
end
[names, values, inputKind] = tableCollection(tables);
records = cell(1, numel(values));
for index = 1:numel(values)
    records{index} = tableRecord(values{index}, names{index}, options.maxCsvElements);
end
if ~usejava('jvm')
    error('mdemat:io:ExclusiveCommitUnavailable', 'Table export requires the MATLAB JVM.');
end
% MATLAB can change its working folder without changing the JVM user.dir.
% Resolve relative paths against the caller's MATLAB folder explicitly.
directory = char(directory);
if ~java.io.File(directory).isAbsolute()
    directory = fullfile(pwd, directory);
end
directory = char(java.io.File(directory).getAbsolutePath());
if isfile(directory)
    error('mdemat:io:DirectoryNotFound', 'Output directory names an existing file: %s', directory);
end
if ~isfolder(directory) && ~options.createDirectory
    error('mdemat:io:DirectoryNotFound', 'Output directory does not exist: %s', directory);
end
recordName = [prefix, '_tables.mat'];
manifestName = [prefix, '_manifest.json'];
csvNames = arrayfun(@(index) sprintf('%s_%03d.csv', prefix, index), ...
    1:numel(values), 'UniformOutput', false);
fileNames = [csvNames, {recordName, manifestName}];
for index = 1:numel(fileNames)
    target = fullfile(directory, fileNames{index});
    if isfolder(target) || isfile(target) && ~options.overwrite
        error('mdemat:io:FileExists', 'Refusing to replace existing output: %s', target);
    end
end
% Stage on the same filesystem, even when DIRECTORY has not been created.
ancestor = directory;
while ~isfolder(ancestor)
    parent = fileparts(ancestor);
    if isempty(parent) || strcmp(parent, ancestor)
        error('mdemat:io:DirectoryNotFound', 'No writable output ancestor exists.');
    end
    ancestor = parent;
end
work = tempname(ancestor);
[created, message] = mkdir(work);
if ~created, error('mdemat:io:WriteFailed', '%s', message); end
cleanup = onCleanup(@() removeStage(work));
payload = struct('Schema', 'MdeMat.tables', 'Version', 1, ...
    'InputKind', inputKind, 'Names', {names}, 'Tables', {records});
% This is also the complete primitive/type/resource preflight for all columns
% and metadata, before CSV staging or any destination mutation.
mdemat.utils.io.writeRecord(fullfile(work, recordName), ...
    struct('Tables', payload, 'Metadata', options.metadata), limits=options.limits);
for index = 1:numel(values)
    view = displayTable(values{index});
    writetable(view, fullfile(work, csvNames{index}), ...
        'Encoding', 'UTF-8', 'WriteRowNames', ~isempty(values{index}.Properties.RowNames));
end
files = repmat(struct('Name', '', 'Role', '', 'Bytes', 0, 'SHA256', ''), 1, numel(values)+1);
for index = 1:numel(files)
    name = fileNames{index};
    if index == numel(files), name = recordName; end
    file = fullfile(work, name);
    listing = dir(file);
    role = 'csv';
    if index == numel(files), role = 'primitive-tables'; end
    files(index) = struct('Name', name, 'Role', role, 'Bytes', listing.bytes, ...
        'SHA256', fileDigest(file));
end
entries = repmat(struct('Name', '', 'CsvFile', ''), 1, numel(names));
for index = 1:numel(names)
    entries(index) = struct('Name', names{index}, 'CsvFile', csvNames{index});
end
manifest = struct('Schema', 'MdeMat.tableExport', 'Version', 1, 'Status', 'COMPLETE', ...
    'Tables', entries, 'RecordFile', recordName, 'Files', files, ...
    'Metadata', options.metadata, ...
    'CsvScope', 'Readable flattened view; primitive record is authoritative for exact reconstruction');
mdemat.utils.io.writeRecord(fullfile(work, manifestName), manifest, limits=options.limits);
committed = strings(1, 0);
try
    if ~isfolder(directory)
        [created, message] = mkdir(directory);
        if ~created, error('mdemat:io:WriteFailed', '%s', message); end
    end
    % An old completion marker cannot remain valid while payloads change.
    oldManifest = fullfile(directory, manifestName);
    if options.overwrite && isfile(oldManifest), delete(oldManifest); end
    for index = 1:numel(fileNames)
        name = fileNames{index};
        moveFile(fullfile(work, name), fullfile(directory, name), options.overwrite);
        committed(end+1) = string(name); %#ok<AGROW>
    end
catch exception
    failure = MException('mdemat:io:TableExportFailed', ...
        'Table export is incomplete in %s. Committed files: %s.', ...
        directory, strjoin(cellstr(committed), ', '));
    throwAsCaller(addCause(failure, exception));
end
manifest.ManifestFile = fullfile(directory, manifestName);
end

function [names, values, kind] = tableCollection(input)
if istable(input)
    names = {'Table'}; values = {input}; kind = 'table';
elseif isstruct(input) && isscalar(input) && ~isempty(fieldnames(input))
    names = fieldnames(input).'; values = cell(1, numel(names)); kind = 'struct';
    for index = 1:numel(names), values{index} = input.(names{index}); end
    if ~all(cellfun(@istable, values))
        error('mdemat:io:InvalidTables', 'Every named value must be a table.');
    end
else
    error('mdemat:io:InvalidTables', 'Supply a table or a nonempty scalar struct of tables.');
end
end

function record = tableRecord(value, name, maxElements)
if ~isempty(properties(value.Properties.CustomProperties))
    error('mdemat:io:UnsupportedTableColumn', 'Custom table properties need explicit primitive conversion.');
end
variables = reshape(value.Properties.VariableNames, 1, []);
columns = cell(1, numel(variables));
count = 0;
for index = 1:numel(variables)
    column = value.(variables{index});
    valid = isnumeric(column) || islogical(column) || ischar(column) || isstring(column) || ...
        iscell(column) && all(cellfun(@isTextCell, column(:)));
    if ~valid
        error('mdemat:io:UnsupportedTableColumn', ...
            'Table %s column %s must contain supported primitive values.', name, variables{index});
    end
    if issparse(column) && ~isa(column, 'double') && ~islogical(column)
        error('mdemat:io:UnsupportedTableColumn', 'Sparse columns require double or logical storage.');
    end
    count = count+numel(column);
    if count > maxElements
        error('mdemat:io:TableCsvBudgetExceeded', 'Flattened CSV exceeds maxCsvElements.');
    end
    columns{index} = column;
end
metadata = struct('Description', value.Properties.Description, ...
    'VariableDescriptions', {value.Properties.VariableDescriptions}, ...
    'VariableUnits', {value.Properties.VariableUnits}, ...
    'DimensionNames', {value.Properties.DimensionNames}, ...
    'RowNames', {value.Properties.RowNames}, 'UserData', {value.Properties.UserData});
record = struct('Name', name, 'Height', height(value), ...
    'VariableNames', {variables}, 'Columns', {columns}, 'Properties', metadata);
end

function valid = isTextCell(value)
valid = ischar(value) && (isrow(value) || isempty(value)) || isstring(value) && isscalar(value);
end

function view = displayTable(value)
view = value;
for index = 1:width(value)
    name = value.Properties.VariableNames{index};
    column = value.(name);
    if ischar(column), continue; end
    shape = size(column);
    columns = prod(shape(2:end));
    if columns == 0
        column = repmat("[]", height(value), 1);
    else
        column = reshape(column, height(value), columns);
        if issparse(column), column = full(column); end
        if isnumeric(column) && ~isreal(column)
            text = arrayfun(@(entry) sprintf('%.17g%+.17gi', real(entry), imag(entry)), ...
                column, 'UniformOutput', false);
            column = string(text);
        end
    end
    view.(name) = column;
end
end

function moveFile(source, target, overwrite)
moveOptions = javaArray('java.nio.file.CopyOption', double(overwrite));
if overwrite
    moveOptions(1) = javaMethod('valueOf', 'java.nio.file.StandardCopyOption', 'REPLACE_EXISTING');
end
javaMethod('move', 'java.nio.file.Files', java.io.File(source).toPath(), ...
    java.io.File(target).toPath(), moveOptions);
end

function digestText = fileDigest(file)
handle = fopen(file, 'rb');
if handle < 0, error('mdemat:io:WriteFailed', 'Cannot verify staged file %s.', file); end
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

function removeStage(work)
if isfolder(work), rmdir(work, 's'); end
end
