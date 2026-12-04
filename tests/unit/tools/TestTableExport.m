classdef TestTableExport < matlab.unittest.TestCase
    % Exact primitive recovery accompanies every readable scientific CSV.
    properties
        Folder
    end
    methods (TestMethodSetup)
        function isolatedOutput(test)
            fixture = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            test.Folder = fixture.Folder;
        end
    end
    methods (Test)
        function exactTypesShapesAndScientificIdentityRoundTrip(test)
            value = table([0.5; 0.25; 0.125], 'VariableNames', {'Scale'});
            value.Tensor = reshape(single(1:12), [3, 2, 2]);
            value.Complex = [1+2i; -3i; 0];
            value.Sparse = sparse([1, 0; 0, 2i; 3, 0]);
            value.Logical = [true; false; true];
            value.Integer = repmat(bitshift(uint64(1), 60)+uint64(3), 3, 1);
            value.Text = ["α"; missing; "β"];
            value.Labels = {'first'; 'second'; 'third'};
            value.Characters = ['ab'; 'cd'; 'ef'];
            value.Order = [NaN; 2; -1];
            value.Properties.RowNames = {'coarse', 'medium', 'fine'};
            value.Properties.DimensionNames = {'Level', 'Quantity'};
            value.Properties.Description = 'Independent scientific values';
            value.Properties.VariableDescriptions{1} = 'mesh scale';
            value.Properties.VariableUnits{1} = 'm';
            value.Properties.UserData = struct('Identity', struct('Field', 'u', ...
                'ComponentIds', [3, 1], 'Comparison', 'exact', 'Reference', 'analytic'), ...
                'ResolvedComponentIds', {{[3, 1], [3, 1], [3, 1]}}, ...
                'Defined', [false; true; true], 'Finite', [false; true; true]);
            source = struct('u_selected', value, 'empty', value([], :));
            metadata = struct('RunReport', struct('WallSeconds', 1.2, 'PeakBytes', NaN));
            output = mdemat.utils.io.writeTables(test.Folder, source, metadata=metadata);
            [restored, manifest] = mdemat.utils.io.readTables(output.ManifestFile);
            test.verifyEqual(restored, source);
            test.verifyEqual(manifest.Metadata, metadata);
            test.verifyTrue(issparse(restored.u_selected.Sparse));
            test.verifyClass(restored.u_selected.Integer, 'uint64');
            test.verifySize(restored.u_selected.Tensor, [3, 2, 2]);
            test.verifyEqual(restored.u_selected.Properties.UserData, value.Properties.UserData);
            test.verifyEqual(numel(manifest.Files), 3);
            test.verifyTrue(all(cellfun(@(name) isfile(fullfile(test.Folder, name)), ...
                {manifest.Files.Name})));
        end

        function oneTableRetainsItsInputKind(test)
            source = table([1; 2], [3; 4], 'VariableNames', {'Value', 'Error'});
            output = mdemat.utils.io.writeTables(test.Folder, source);
            restored = mdemat.utils.io.readTables(output.ManifestFile);
            test.verifyClass(restored, 'table');
            test.verifyEqual(restored, source);
        end

        function cellUserDataIsKeptAsOneMetadataValue(test)
            source = table([1; 2]);
            cases = {{'alpha', 'beta'}, {}, {struct('Field', 'u'), [1, NaN]}};
            for index = 1:numel(cases)
                source.Properties.UserData = cases{index};
                output = mdemat.utils.io.writeTables(test.Folder, source, ...
                    prefix="userdata_"+index);
                restored = mdemat.utils.io.readTables(output.ManifestFile);
                test.verifyEqual(restored.Properties.UserData, cases{index});
                test.verifyEqual(restored, source);
            end
        end

        function relativeOutputUsesTheCurrentMatlabFolder(test)
            originalFolder = pwd;
            cleanup = onCleanup(@() cd(originalFolder));
            cd(test.Folder);
            source = table([1; 2]);
            output = mdemat.utils.io.writeTables('relative-output', source, createDirectory=true);
            test.verifyTrue(isfile(fullfile(test.Folder, 'relative-output', 'assessment_manifest.json')));
            test.verifyEqual(mdemat.utils.io.readTables(output.ManifestFile), source);
        end

        function refusalsDoNotCreateDestinationOrClobberExistingExport(test)
            folder = fullfile(test.Folder, 'new');
            source = table([1; 2]);
            test.verifyError(@() mdemat.utils.io.writeTables(folder, source), ...
                'mdemat:io:DirectoryNotFound');
            test.verifyFalse(isfolder(folder));
            first = mdemat.utils.io.writeTables(folder, source, createDirectory=true);
            before = fileread(first.ManifestFile);
            test.verifyError(@() mdemat.utils.io.writeTables(folder, table(99)), ...
                'mdemat:io:FileExists');
            test.verifyEqual(fileread(first.ManifestFile), before);
            test.verifyEqual(mdemat.utils.io.readTables(first.ManifestFile), source);
            mdemat.utils.io.writeTables(folder, table(99), overwrite=true);
            test.verifyEqual(mdemat.utils.io.readTables(first.ManifestFile), table(99));
        end

        function unsupportedValuesFailBeforeDestinationMutation(test)
            folder = fullfile(test.Folder, 'unsupported');
            objectColumn = table(datetime(2025, 1, 1), 'VariableNames', {'Date'});
            test.verifyError(@() mdemat.utils.io.writeTables(folder, objectColumn, createDirectory=true), ...
                'mdemat:io:UnsupportedTableColumn');
            test.verifyFalse(isfolder(folder));
            source = table(1);
            source.Properties.UserData = struct('Callback', @sin);
            test.verifyError(@() mdemat.utils.io.writeTables(folder, source, createDirectory=true), ...
                'mdemat:io:UnsupportedValue');
            test.verifyFalse(isfolder(folder));
            test.verifyError(@() mdemat.utils.io.writeTables(folder, struct('notTable', 1), ...
                createDirectory=true), 'mdemat:io:InvalidTables');
            test.verifyFalse(isfolder(folder));
        end

        function csvIdentityCannotSilentlyDisagreeWithTheExactRecord(test)
            output = mdemat.utils.io.writeTables(test.Folder, table([1; 2]));
            file = fullfile(test.Folder, output.Tables(1).CsvFile);
            handle = fopen(file, 'a');
            test.assertGreaterThanOrEqual(handle, 0);
            fprintf(handle, '\nchanged'); fclose(handle);
            test.verifyError(@() mdemat.utils.io.readTables(output.ManifestFile), ...
                'mdemat:io:TableExportIdentity');
        end

        function savedFileNamesAndMembershipAreValidatedBeforeImport(test)
            output = mdemat.utils.io.writeTables(test.Folder, table(1));
            manifest = mdemat.utils.io.readRecord(output.ManifestFile);
            manifest.RecordFile = '../outside.mat';
            mdemat.utils.io.writeRecord(output.ManifestFile, manifest, overwrite=true);
            test.verifyError(@() mdemat.utils.io.readTables(output.ManifestFile), ...
                'mdemat:io:InvalidTableExport');
        end

        function budgetsAndSafePrefixesAreCheckedBeforeWriting(test)
            folder = fullfile(test.Folder, 'budget');
            test.verifyError(@() mdemat.utils.io.writeTables(folder, table(ones(3, 2)), ...
                createDirectory=true, maxCsvElements=1), 'mdemat:io:TableCsvBudgetExceeded');
            test.verifyFalse(isfolder(folder));
            test.verifyError(@() mdemat.utils.io.writeTables(folder, table(1), ...
                createDirectory=true, prefix="../escape"), 'mdemat:io:InvalidTablePrefix');
            test.verifyFalse(isfolder(folder));
        end

        function failedCommitReportsIncompleteOutputAndKeepsNumericalValues(test)
            blocked = fullfile(test.Folder, 'file');
            handle = fopen(blocked, 'w'); fprintf(handle, 'owned'); fclose(handle);
            directory = fullfile(blocked, 'nested');
            source = table([1; 2]);
            test.verifyError(@() mdemat.utils.io.writeTables(directory, source, createDirectory=true), ...
                'mdemat:io:TableExportFailed');
            test.verifyEqual(source.Var1, [1; 2]);
            test.verifyFalse(isfile(fullfile(directory, 'assessment_manifest.json')));
            test.verifyEqual(fileread(blocked), 'owned');
        end
    end
end
