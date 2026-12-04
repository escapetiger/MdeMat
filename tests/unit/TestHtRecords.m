classdef TestHtRecords < matlab.unittest.TestCase
    % Numeric HT boundaries remain usable without the optional backend.
    methods (Test)
        function defaultSetupDoesNotActivateAnOptionalBackend(test)
            originalPath = path;
            cleanup = onCleanup(@() path(originalPath));
            removeBackendPaths();
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            addpath(root);
            setupMdeMat();
            % A class loaded by an earlier optional session can remain cached
            % after its directory leaves the path. Never clear user classes.
            scopedPath = path;
            if isempty(which('htensor'))
                test.verifyError(@() mdemat.data.lowrank.restoreHt(tinyRecord()), ...
                    'mdemat:lowrank:MissingHTBackend');
            else
                % Test genuine absence in an isolated process. A previous
                % optional session must neither skip this test nor clear the
                % caller's classes and native tensor objects.
                verifyFreshAbsence(test,root,tinyRecord());
            end
            test.verifyEqual(path, scopedPath);
            clear cleanup;
            test.verifyEqual(path, originalPath);
        end

        function snapshotRequiresANativeTensor(test)
            before = path;
            test.verifyError(@() mdemat.data.lowrank.snapshotHt(zeros(2, 1)), ...
                'mdemat:lowrank:InvalidHTTensor');
            test.verifyError(@() mdemat.data.lowrank.snapshotHt(tinyRecord()), ...
                'mdemat:lowrank:InvalidHTTensor');
            test.verifyEqual(path, before);
        end

        function schemaShapeAndModeMetadataAreValidatedBeforeImport(test)
            record = tinyRecord(); record.SavedClass = 'arbitraryConstructor';
            verifyInvalid(test, record);
            record = tinyRecord(); record.Shape = [2; 1];
            verifyInvalid(test, record);
            record = tinyRecord(); record.Shape = [2, nan];
            verifyInvalid(test, record);
            record = tinyRecord(); record.Shape = [2, 0];
            verifyInvalid(test, record);
            record = tinyRecord(); record.ModeOrder = [1, 1];
            verifyInvalid(test, record);
            record = tinyRecord(); record.Axes = {'x', 'x'};
            verifyInvalid(test, record);
            record = tinyRecord(); record.Provenance.ArchiveSHA256 = 'unverified';
            verifyInvalid(test, record);
        end

        function treeAndLeafMapsMustDefineOneOrderedBinaryTree(test)
            record = tinyRecord(); record.Children(1, :) = [2, 2];
            verifyInvalid(test, record);
            record = tinyRecord(); record.Children(1, :) = [2, 0];
            verifyInvalid(test, record);
            record = tinyRecord(); record.Children(2, :) = [1, 3];
            verifyInvalid(test, record);
            record = tinyRecord(); record.DimToNode = [2, 2];
            verifyInvalid(test, record);
            record = tinyRecord(); record.DimToNode = [1, 3];
            verifyInvalid(test, record);
        end

        function factorShapesRanksAndFiniteValuesAreCheckedBeforeImport(test)
            record = tinyRecord(); record.LeafBases{2} = ones(3, 1);
            verifyInvalid(test, record);
            record = tinyRecord(); record.LeafBases{2} = ones(2, 2);
            verifyInvalid(test, record);
            record = tinyRecord(); record.Transfers{1} = ones(1, 1, 2);
            verifyInvalid(test, record);
            record = tinyRecord(); record.LeafBases{2}(1) = inf;
            verifyInvalid(test, record);
            record = tinyRecord(); record.Transfers{1} = nan;
            verifyInvalid(test, record);
            record = tinyRecord(); record.Transfers{2} = 1;
            verifyInvalid(test, record);
            record = tinyRecord(); record.LeafBases{1} = @sin;
            verifyInvalid(test, record);
        end

        function modeMetricsMustBeFiniteMatchingHermitianPositiveDefinite(test)
            record = tinyRecord(); record.ModeMetrics{1} = eye(3);
            verifyInvalid(test, record);
            record = tinyRecord(); record.ModeMetrics{1} = [1, 1i; 0, 1];
            verifyInvalid(test, record);
            record = tinyRecord(); record.ModeMetrics{1} = diag([1, 0]);
            verifyInvalid(test, record);
            record = tinyRecord(); record.ModeMetrics{1} = diag([1, -1]);
            verifyInvalid(test, record);
            record = tinyRecord(); record.ModeMetrics{1} = diag([1, inf]);
            verifyInvalid(test, record);
        end

        function payloadCapacityIsCheckedBeforeNativeLookup(test)
            record = tinyRecord();
            before = path;
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record, maxBytes=1), ...
                'mdemat:lowrank:HTBudgetExceeded');
            test.verifyEqual(path, before);
        end
    end
end

function record = tinyRecord()
% X(i,1)=[1;2](i), represented by a root and two rank-one leaves.
source = struct('Repository', ...
    'https://www.epfl.ch/labs/anchp/index-html/software/htucker/', ...
    'Version', '1.2', 'ArchiveSHA256', ...
    '5cae5f7a7d67b1c0d1a30f0f9fa1160defa91412b7f63dd056591421951a79bc', ...
    'License', 'BSD-2-Clause');
record = struct('Schema', 'MdeMat.htensor', 'Version', 1, 'Shape', [2, 1], ...
    'Children', [2, 3; 0, 0; 0, 0], 'DimToNode', [2, 3], ...
    'LeafBases', {{[], [1; 2], 1}}, 'Transfers', {{1, [], []}}, ...
    'Axes', {{'x', 'singleton'}}, 'ModeOrder', [1, 2], ...
    'ModeMetrics', {{eye(2), []}}, 'Provenance', source);
end

function verifyInvalid(test, record)
before = path;
test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
    'mdemat:lowrank:InvalidHTRecord');
test.verifyEqual(path, before);
end

function removeBackendPaths()
% Scope only path entries that expose an htensor class; never clear classes.
folders = strsplit(path, pathsep);
for index = 1:numel(folders)
    if isfolder(fullfile(folders{index}, '@htensor'))
        rmpath(folders{index});
    end
end
end

function verifyFreshAbsence(test,root,record)
folder=tempname;mkdir(folder);
cleanup=onCleanup(@()rmdir(folder,'s'));
input=fullfile(folder,'input.mat');save(input,'root','record');
script=fullfile(folder,'check.m');fid=fopen(script,'w');
fprintf(fid,'load(''%s'',''root'',''record''); addpath(root); setupMdeMat();\n',strrep(input,'''',''''''));
fprintf(fid,'assert(isempty(which(''htensor'')));\n');
fprintf(fid,'try; mdemat.data.lowrank.restoreHt(record); error(''probe:ExpectedFailure'',''Expected missing backend''); catch failure; assert(strcmp(failure.identifier,''mdemat:lowrank:MissingHTBackend'')); end\n');
fclose(fid);
executable=fullfile(matlabroot,'bin','matlab');
if ispc,executable=[executable,'.exe'];end
args={executable,'-batch',['run(''',strrep(script,'''',''''''),''')']};
if ispc,args=[args(1),{'-wait'},args(2:end)];end
native=javaArray('java.lang.String',numel(args));
for k=1:numel(args),native(k)=java.lang.String(args{k});end
builder=java.lang.ProcessBuilder(native);
builder.redirectErrorStream(true);
log=fullfile(folder,'child.log');builder.redirectOutput(java.io.File(log));
process=builder.start();
finished=process.waitFor(120,java.util.concurrent.TimeUnit.SECONDS);
if ~finished,process.destroyForcibly();end
test.assertTrue(finished,'The isolated absent-backend check timed out.');
test.verifyEqual(process.exitValue(),0,fileread(log));
end
