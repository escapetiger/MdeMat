classdef TestHtPilot < matlab.unittest.TestCase
    % Optional native-HT suite; default core suites do not load htucker.
    properties (SetAccess = private)
        Result
        Root
    end
    methods (TestClassSetup)
        function executePinnedStudy(test)
            test.Root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(test.Root, 'benchmarks')));
            test.Result = htSeparatedOperatorStudy();
        end
    end
    methods (Test)
        function complexActionPreservesAnUnbalancedTreeAndSingletonMode(test)
            summary = test.Result.Summary;
            test.verifyLessThan(summary.RelativeActionError, 2e-13);
            test.verifyLessThan(summary.SampleAbsoluteError, 2e-12);
            test.verifyEqual(summary.Shape, [3, 4, 1, 2]);
            test.verifyTrue(summary.TreePreserved);
            test.verifyTrue(summary.PathRestored);
            test.verifyTrue(summary.RngRestored);
        end
        function productMetricTruncationAndRankCapAreSeparateContracts(test)
            summary = test.Result.Summary;
            test.verifyTrue(summary.ToleranceMet);
            test.verifyLessThanOrEqual(summary.RelativeCompressionError, summary.Tolerance);
            test.verifyTrue(all(summary.NodeRanks <= summary.RankCap));
            test.verifyFalse(summary.CapOneToleranceMet);
            test.verifyGreaterThan(summary.CapOneRelativeError, 1e-5);
            test.verifyEqual(summary.CapOneNodeRanks, ones(1, 7));
            test.verifyEqual(summary.NativePhysicalNorm, summary.PhysicalNorm, RelTol=2e-13);
        end
        function malformedTreeMapsRanksAxesMetricsAndCapacityAreRejected(test)
            summary = test.Result.Summary;
            test.verifyTrue(summary.PermutationRejected);
            test.verifyTrue(summary.TreeRejected);
            test.verifyTrue(summary.LeafMapRejected);
            test.verifyTrue(summary.RankRejected);
            test.verifyTrue(summary.MetricRejected);
            test.verifyTrue(summary.BudgetRejected);
            record = test.Result.Record;
            record.Axes{2} = record.Axes{1};
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
            record = test.Result.Record;
            record.Provenance = struct('Class', 'untrustedSavedConstructor');
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
            record = test.Result.Record;
            record.Children(1, 2) = record.Children(1, 1);
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
            record = test.Result.Record;
            record.Shape(1) = record.Shape(1)+1;
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
            record = test.Result.Record;
            record.Transfers{1} = cat(3, record.Transfers{1}, record.Transfers{1});
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
            record = test.Result.Record;
            record.LeafBases{record.DimToNode(1)}(1) = NaN;
            test.verifyError(@() mdemat.data.lowrank.restoreHt(record), ...
                'mdemat:lowrank:InvalidHTRecord');
        end
        function complexPureRecordsRoundTripThroughMATAndJSON(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(test.Root, 'third_party', 'htucker', 'src')));
            record = test.Result.Record;
            for format = {'.mat', '.json'}
                file = [tempname, format{1}];
                cleanup = onCleanup(@() removeFile(file));
                mdemat.utils.io.writeRecord(file, record);
                recovered = mdemat.utils.io.readRecord(file);
                test.verifyEqual(recovered, record);
                [tensor, context] = mdemat.data.lowrank.restoreHt(recovered);
                saved = mdemat.data.lowrank.snapshotHt(tensor, axes=context.Axes, ...
                    modeOrder=context.ModeOrder, modeMetrics=context.ModeMetrics, ...
                    provenance=context.Provenance);
                test.verifyEqual(saved, record);
                test.verifyFalse(tensor.is_orthog);
                clear cleanup;
            end
        end
        function realSingleZeroRetainsNativeTwoModeShape(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(test.Root, 'third_party', 'htucker', 'src')));
            children = [2, 3; 0, 0; 0, 0];
            bases = {[], zeros(3, 1, 'single'), ones(1, 1, 'single')};
            transfers = {ones(1, 1, 'single'), [], []};
            tensor = htensor(children, [2, 3], bases, transfers, false);
            record = mdemat.data.lowrank.snapshotHt(tensor, axes={'x', 'singleton'}, ...
                provenance=test.Result.Record.Provenance);
            restored = mdemat.data.lowrank.restoreHt(record);
            test.verifyEqual(record.Shape, [3, 1]);
            test.verifyClass(full(restored), 'single');
            test.verifyEqual(full(restored), zeros(3, 1, 'single'));
            recovered = mdemat.data.lowrank.snapshotHt(restored, axes=record.Axes, ...
                provenance=record.Provenance);
            test.verifyEqual(recovered, record);
        end
        function sparseComplexLeavesAndMixedPrecisionFactorsKeepTheirStorage(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(test.Root, 'third_party', 'htucker', 'src')));
            children = [2, 3; 0, 0; 0, 0];
            left = [1+2i, 0; -0.5i, 2-1i];
            right = [0, 1-0.3i; 2+0.5i, 0; -1i, 0.7];
            root = [0.7+0.2i, -0.4i; 0.3, 1-0.1i];
            reference = left*root*right.';
            % Sparse storage is supported for native leaf matrices. The root
            % transfer remains a dense matrix, as in the reviewed native path.
            cases = {{[], sparse(left), sparse(right)}, ...
                {[], single(left), single(right)}};
            for index = 1:numel(cases)
                tensor = htensor(children, [2, 3], cases{index}, {root, [], []}, false);
                record = mdemat.data.lowrank.snapshotHt(tensor, axes={'x', 'v'}, ...
                    provenance=test.Result.Record.Provenance);
                restored = mdemat.data.lowrank.restoreHt(record);
                test.verifyEqual(restored.U, tensor.U);
                test.verifyEqual(restored.B, tensor.B);
                test.verifyEqual(issparse(restored.U{2}), index == 1);
                test.verifyClass(restored.U{2}, class(cases{index}{2}));
                test.verifyClass(record.Transfers{1}, 'double');
                if index == 1
                    test.verifyTrue(issparse(record.LeafBases{2}));
                    test.verifyTrue(issparse(record.LeafBases{3}));
                    relativeTolerance = 2e-14;
                else
                    test.verifyClass(record.LeafBases{2}, 'single');
                    test.verifyClass(record.LeafBases{3}, 'single');
                    relativeTolerance = 5e-6;
                end
                values = full(restored);
                test.verifyLessThanOrEqual(norm(double(values)-reference, 'fro'), ...
                    relativeTolerance*norm(reference, 'fro'));
                for format = {'.mat', '.json'}
                    file = [tempname, format{1}];
                    cleanup = onCleanup(@() removeFile(file));
                    mdemat.utils.io.writeRecord(file, record);
                    recovered = mdemat.utils.io.readRecord(file);
                    test.verifyEqual(recovered, record);
                    test.verifyEqual(issparse(recovered.LeafBases{2}), index == 1);
                    test.verifyClass(recovered.LeafBases{2}, class(record.LeafBases{2}));
                    saved = mdemat.data.lowrank.snapshotHt( ...
                        mdemat.data.lowrank.restoreHt(recovered), axes=record.Axes, ...
                        provenance=record.Provenance);
                    test.verifyEqual(saved, record);
                    clear cleanup;
                end
            end
        end
        function denseReferenceCapacityIsCheckedBeforeMaterialization(test)
            test.verifyError(@() htSeparatedOperatorStudy(maxDenseEntries=1), ...
                'mdemat:lowrank:HTDenseBudgetExceeded');
        end
        function alteredProvenanceIsRejectedBeforeBackendActivation(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            source = fullfile(temporary.Folder, 'src');
            mkdir(fullfile(source, '@htensor'));
            original = fullfile(test.Root, 'third_party', 'htucker', 'provenance.json');
            provenance = jsondecode(fileread(original));
            provenance.files = [];
            file = fullfile(temporary.Folder, 'provenance.json');
            handle = fopen(file, 'w');
            test.assertGreaterThanOrEqual(handle, 0);
            guard = onCleanup(@() fclose(handle));
            fwrite(handle, jsonencode(provenance), 'char');
            clear guard;
            originalPath = path;
            try
                htSeparatedOperatorStudy(backendRoot=source);
                test.assertFail('An altered source manifest was accepted.');
            catch failure
                test.verifyEqual(failure.identifier, 'mdemat:lowrank:UnverifiedHTBackend');
                test.verifySubstring(failure.message, 'pinned provenance file identity');
            end
            test.verifyEqual(path, originalPath);
        end
        function extraBackendFilesAreRejectedBeforeActivation(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            backend = fullfile(temporary.Folder, 'htucker');
            original = fullfile(test.Root, 'third_party', 'htucker');
            test.assertTrue(copyfile(original, backend));
            source = fullfile(backend, 'src');
            % An added P-code file could take precedence over reviewed .m
            % code. Membership rejection must happen before adding its path.
            file = fullfile(source, '@htensor', 'htensor.p');
            handle = fopen(file, 'w');
            test.assertGreaterThanOrEqual(handle, 0);
            guard = onCleanup(@() fclose(handle));
            fwrite(handle, 'unexpected backend file', 'char');
            clear guard;
            originalPath = path;
            try
                htSeparatedOperatorStudy(backendRoot=source);
                test.assertFail('An extra backend file was accepted.');
            catch failure
                test.verifyEqual(failure.identifier, 'mdemat:lowrank:UnverifiedHTBackend');
                test.verifySubstring(failure.message, 'complete backend file membership');
            end
            test.verifyEqual(path, originalPath);
        end
        function relativeBackendPathResolvesWithoutChangingCallerState(test)
            originalFolder = pwd;
            folderGuard = onCleanup(@() cd(originalFolder));
            originalPath = path;
            cd(test.Root);
            result = htSeparatedOperatorStudy(backendRoot=fullfile('third_party', 'htucker', 'src'));
            test.verifyTrue(result.Summary.ToleranceMet);
            test.verifyTrue(result.Summary.PathRestored);
            test.verifyEqual(path, originalPath);
            clear folderGuard;
            test.verifyEqual(pwd, originalFolder);
        end
    end
end

function removeFile(file)
if isfile(file), delete(file); end
end
