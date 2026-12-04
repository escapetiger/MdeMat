function initializeProject()
%INITIALIZEPROJECT Index the current checkout using native MATLAB project APIs.
%   Only toolbox is added to the project path. Source membership follows the
%   files and directories present before opening the project, so stale project
%   metadata cannot restore removed source locations into the index.
root = fileparts(fileparts(mfilename('fullpath')));
toolboxFolder = fullfile(root, 'toolbox');
assert(isfolder(toolboxFolder), 'mdemat:build:ProjectSourceMissing', ...
    'The checkout must contain a toolbox directory.');
folders = {'toolbox', 'tests', 'benchmarks', 'docs', 'buildUtilities', ...
    'third_party', '.github'};
[sourceFiles, sourceFolders] = sourceInventory(root, folders);
expected = pathKeys([sourceFiles; sourceFolders]);

project = matlab.project.currentProject;
alreadyOpen = ~isempty(project);
if alreadyOpen
    assert(isequal(pathKeys(string(project.RootFolder)), pathKeys(string(root))), ...
        'mdemat:build:ProjectAlreadyOpen', ...
        'Close the other MATLAB project before indexing this checkout.');
else
    if isfile(fullfile(root, 'MdeMat.prj'))
        project = matlab.project.loadProject(root);
    else
        project = matlab.project.createProject(Folder=root, Name="MdeMat");
    end
    closeProject = onCleanup(@() close(project)); %#ok<NASGU>
end

members = project.Files;
projectFile = pathKeys(string(fullfile(root, 'MdeMat.prj')));
for index = 1:numel(members)
    filename = string(members(index).Path);
    key = pathKeys(filename);
    if ~ismember(key, expected) && key ~= projectFile
        project.removeFile(filename);
    end
end

% Opening project metadata may recreate registered folders. Remove only empty
% directories created by this open; directories present in the checkout stay.
[openedFiles, openedFolders] = sourceInventory(root, folders);
assert(all(ismember(pathKeys(openedFiles), [pathKeys(sourceFiles); projectFile])), ...
    'mdemat:build:ProjectSourceChanged', ...
    'Opening project metadata unexpectedly created source files.');
created = openedFolders(~ismember(pathKeys(openedFolders), pathKeys(sourceFolders)));
[~, order] = sort(strlength(created), 'descend');
for index = reshape(order, 1, [])
    folder = created(index);
    contents = dir(folder);
    contents = contents(~ismember({contents.name}, {'.', '..'}));
    if isempty(contents), rmdir(folder); end
end

projectPaths = project.ProjectPath;
for index = 1:numel(projectPaths)
    if pathKeys(string(projectPaths(index).File)) ~= pathKeys(string(toolboxFolder))
        project.removePath(projectPaths(index).File);
    end
end
projectPaths = project.ProjectPath;
if isempty(projectPaths)
    project.addPath(toolboxFolder);
end
for index = 1:numel(folders)
    folder = fullfile(root, folders{index});
    if isfolder(folder), project.addFolderIncludingChildFiles(folder); end
end
indexed = pathKeys(string({project.Files.Path}).');
for index = 1:numel(sourceFiles)
    if pathKeys(sourceFiles(index)) ~= projectFile && ...
            ~ismember(pathKeys(sourceFiles(index)), indexed)
        project.addFile(sourceFiles(index));
    end
end
end

function [files, directories] = sourceInventory(root, folders)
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
end

function value = pathKeys(value)
value = replace(string(value), '\', '/');
value = regexprep(value, '/+$', '');
if ispc, value = lower(value); end
end
