function report = verifyNativeProject()
%VERIFYNATIVEPROJECT Verify a copied MATLAB project's index and portable paths.
%   All current source files, including tests and callable documentation, must
%   retain their bytes and project membership after opening a native temporary
%   checkout. Project metadata must neither restore removed source directories
%   nor retain references to another checkout. Only the owned copy is removed.
root = fileparts(fileparts(mfilename('fullpath')));
folders = {'toolbox', 'tests', 'benchmarks', 'docs', 'buildUtilities', ...
    'third_party', '.github'};
expected = sourceInventory(root, folders);
work = tempname;
mkdir(work);
originalPath = path;
originalFolder = pwd;
originalProject = matlab.project.currentProject;
originalProjectRoot = '';
if ~isempty(originalProject), originalProjectRoot = char(originalProject.RootFolder); end
cleanup = onCleanup(@() cleanProject(work, originalPath, originalFolder, originalProjectRoot));

for index = 1:numel(folders)
    folder = fullfile(root, folders{index});
    if isfolder(folder), copyfile(folder, fullfile(work, folders{index})); end
end
if isfolder(fullfile(root, 'resources'))
    copyfile(fullfile(root, 'resources'), fullfile(work, 'resources'));
end
files = dir(root);
files = files(~[files.isdir]);
for index = 1:numel(files), copyfile(fullfile(root, files(index).name), work); end
assert(isequal(sourceInventory(work, folders), expected), ...
    'mdemat:build:ProjectCopy', 'The native checkout differs from its source inventory.');

if ~isempty(originalProject), close(originalProject); end
project = matlab.project.loadProject(work);
assert(pathKeys(string(project.RootFolder)) == pathKeys(string(work)), ...
    'mdemat:build:ProjectRoot', 'Project root did not follow its copied location.');
assert(isequal(sourceInventory(work, folders), expected), ...
    'mdemat:build:ProjectSourceChanged', ...
    'Opening project metadata changed source files or recreated source directories.');

members = string({project.Files.Path}).';
keys = pathKeys(members);
nativeRoot = pathKeys(string(work));
assert(all(startsWith(keys, nativeRoot + "/")), ...
    'mdemat:build:ProjectMembership', 'The project contains entries outside its checkout.');
assert(all(isfile(members) | isfolder(members)), ...
    'mdemat:build:ProjectMembership', 'The project contains stale or uncopied entries.');
relativeMembers = extractAfter(keys, strlength(nativeRoot) + 1);
allowed = pathKeys([expected.Files; expected.Folders]);
assert(all(ismember(relativeMembers, allowed)), ...
    'mdemat:build:ProjectMembership', 'The project indexes files outside its source inventory.');
required = expected.Files(expected.Files ~= "MdeMat.prj");
assert(all(ismember(pathKeys(required), relativeMembers)), ...
    'mdemat:build:ProjectMembership', 'Current source files are missing from the project index.');

projectPaths = project.ProjectPath;
toolboxFolder = fullfile(work, 'toolbox');
assert(numel(projectPaths) == 1 && ...
    pathKeys(string(projectPaths(1).File)) == pathKeys(string(toolboxFolder)), ...
    'mdemat:build:ProjectPath', 'Only the copied toolbox root may enter the project path.');
resolved = which('mdemat.utils.environment.versionInfo');
assert(pathKeys(string(resolved)) == pathKeys(string(fullfile(toolboxFolder, ...
        '+mdemat', '+utils', '+environment', 'versionInfo.m'))), ...
    'mdemat:build:ProjectPath', 'MATLAB resolves toolbox code outside the copied project.');
report = struct('passed', true, 'release', version('-release'), ...
    'nativeRoot', work, 'resolvedSource', resolved, 'members', numel(members), ...
    'pathFolders', numel(projectPaths), 'sourceFiles', numel(expected.Files), ...
    'sourceDirectories', numel(expected.Folders), 'sourceContentUnchanged', true, ...
    'sourceDirectoriesUnchanged', true, 'sourceMembershipComplete', true, ...
    'projectPathsPortable', true, 'cleanupComplete', false);
clear cleanup
report.cleanupComplete = ~isfolder(work);
assert(report.cleanupComplete, 'mdemat:build:ProjectCleanup', ...
    'The owned native project directory was not removed.');
metadata = jsondecode(fileread(fullfile(root, 'toolbox', 'resources', 'toolbox.json')));
writeBuildEvidence(fullfile(root, 'release', "native-project-" + metadata.version + ".json"), report);
end

function result = sourceInventory(root, folders)
files = strings(0, 1);
directories = strings(0, 1);
for index = 1:numel(folders)
    folder = fullfile(root, folders{index});
    if ~isfolder(folder), continue; end
    entries = dir(fullfile(folder, '**', '*'));
    entries = entries(~ismember({entries.name}, {'.', '..'}));
    names = string(fullfile({entries.folder}, {entries.name})).';
    files = [files; names(~[entries.isdir])]; %#ok<AGROW>
    directories = [directories; string(folder); names([entries.isdir])]; %#ok<AGROW>
end
entries = dir(root);
entries = entries(~[entries.isdir]);
files = unique([files; string(fullfile({entries.folder}, {entries.name})).']);
directories = unique(directories);
digests = strings(size(files));
for index = 1:numel(files), digests(index) = fileDigest(files(index)); end
prefixLength = strlength(string(root)) + 1;
result = struct('Files', replace(extractAfter(files, prefixLength), '\', '/'), ...
    'SHA256', digests, 'Folders', replace(extractAfter(directories, prefixLength), '\', '/'));
end

function digest = fileDigest(file)
stream = fopen(file, 'rb');
assert(stream >= 0, 'mdemat:build:ProjectRead', 'Cannot read source file %s.', file);
closeStream = onCleanup(@() fclose(stream)); %#ok<NASGU>
algorithm = java.security.MessageDigest.getInstance('SHA-256');
while ~feof(stream)
    bytes = fread(stream, 1024*1024, '*uint8');
    if ~isempty(bytes), algorithm.update(bytes); end
end
raw = reshape(typecast(algorithm.digest(), 'uint8'), 1, []);
digest = string(reshape(lower(dec2hex(raw, 2)).', 1, []));
end

function value = pathKeys(value)
value = replace(string(value), '\', '/');
value = regexprep(value, '/+$', '');
if ispc, value = lower(value); end
end

function cleanProject(work, originalPath, originalFolder, originalProjectRoot)
project = matlab.project.currentProject;
if ~isempty(project) && pathKeys(string(project.RootFolder)) == pathKeys(string(work))
    close(project);
end
if ~isempty(originalProjectRoot)
    project = matlab.project.currentProject;
    if isempty(project), matlab.project.loadProject(originalProjectRoot); end
end
cd(originalFolder);
path(originalPath);
if isfolder(work), rmdir(work, 's'); end
end
