function directory = outputDirectory(studyId, requestedDirectory)
%STUDYOUTPUTDIRECTORY Resolve an explicit or unique source-independent run path.
%   No directories are created here. Checkout defaults live under outputs;
%   installed examples use the first MATLAB userpath, or tempdir if absent.
%   An explicit requestedDirectory is respected, including relative paths.
arguments
    studyId {mustBeTextScalar}
    requestedDirectory {mustBeTextScalar} = ""
end
if strlength(requestedDirectory) > 0
    directory = char(requestedDirectory);
    return;
end
id = regexprep(char(studyId), '[^A-Za-z0-9_-]', '_');
if isempty(id), error('mdemat:execution:StudyId', 'Supply a nonempty study identity.'); end
try
    base = fullfile(mdemat.utils.environment.projectRoot(), 'outputs', 'studies');
catch exception
    if ~strcmp(exception.identifier, 'mdemat:environment:NotCheckout'), rethrow(exception); end
    folders = strsplit(userpath, pathsep);
    folders = folders(~cellfun(@isempty, folders));
    if isempty(folders), base = fullfile(tempdir, 'MdeMat', 'studies');
    else, base = fullfile(folders{1}, 'MdeMat', 'studies'); end
end
[~, unique] = fileparts(tempname);
directory = fullfile(base, id, ['run_', unique]);
end
