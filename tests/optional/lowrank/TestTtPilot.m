classdef TestTtPilot < matlab.unittest.TestCase
    % Explicit optional capability suite; default core suites need no backend.
    properties (SetAccess = private)
        Result
        Root
    end
    methods (TestClassSetup)
        function executePinnedStudy(test)
            test.Root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(test.Root, 'benchmarks')));
            test.Result = ttSeparatedOperatorStudy();
        end
    end
    methods (Test)
        function complexSeparatedActionAndIndexedSamples(test)
            summary = test.Result.Summary;
            test.verifyLessThan(summary.RelativeActionError, 2e-13);
            test.verifyLessThan(summary.SampleAbsoluteError, 2e-12);
            test.verifyEqual(summary.Shape, [3, 4, 1, 2]);
            test.verifyTrue(summary.PathRestored);
            test.verifyTrue(summary.RngRestored);
        end
        function physicalRoundingAndRankCapAreDistinctContracts(test)
            summary = test.Result.Summary;
            test.verifyTrue(summary.ToleranceMet);
            test.verifyLessThanOrEqual(summary.RelativeCompressionError, summary.Tolerance);
            test.verifyTrue(all(summary.Ranks <= summary.RankCap));
            test.verifyFalse(summary.CapOneToleranceMet);
            test.verifyGreaterThan(summary.CapOneRelativeError, 1e-5);
            test.verifyEqual(summary.CapOneRanks, ones(1, 5));
            test.verifyEqual(summary.NativePhysicalNorm, summary.PhysicalNorm, RelTol=2e-13);
        end
        function recordsRejectMalformedRanksAxesMetricsAndBudgets(test)
            summary = test.Result.Summary;
            test.verifyTrue(summary.PermutationRejected);
            test.verifyTrue(summary.ShapeRejected);
            test.verifyTrue(summary.RankRejected);
            test.verifyTrue(summary.MetricRejected);
            test.verifyTrue(summary.BudgetRejected);
            record = test.Result.Record;
            record.Axes{2} = record.Axes{1};
            test.verifyError(@() mdemat.data.lowrank.restoreTt(record), ...
                'mdemat:lowrank:InvalidTTRecord');
            record = test.Result.Record;
            record.Provenance = struct('Class', 'untrustedSavedConstructor');
            test.verifyError(@() mdemat.data.lowrank.restoreTt(record), ...
                'mdemat:lowrank:InvalidTTRecord');
        end
        function complexPureRecordsRoundTripThroughMATAndJSON(test)
            source = fullfile(test.Root, 'third_party', 'tt_toolbox', 'src');
            test.applyFixture(matlab.unittest.fixtures.PathFixture(source));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(source, 'core')));
            record = test.Result.Record;
            for format = {'.mat', '.json'}
                file = [tempname, format{1}];
                cleanup = onCleanup(@() removeFile(file));
                mdemat.utils.io.writeRecord(file, record);
                recovered = mdemat.utils.io.readRecord(file);
                test.verifyEqual(recovered, record);
                [tensor, context] = mdemat.data.lowrank.restoreTt(recovered);
                saved = mdemat.data.lowrank.snapshotTt(tensor, axes=context.Axes, ...
                    modeOrder=context.ModeOrder, modeMetrics=context.ModeMetrics, ...
                    provenance=context.Provenance);
                test.verifyEqual(saved, record);
                clear cleanup;
            end
        end
        function singleModeZeroTensorKeepsItsDeclaredShape(test)
            source = fullfile(test.Root, 'third_party', 'tt_toolbox', 'src');
            test.applyFixture(matlab.unittest.fixtures.PathFixture(source));
            record = test.Result.Record;
            record.Shape = 3;
            record.Cores = {zeros(1, 3, 'single')};
            record.Axes = {'single-axis'};
            record.ModeOrder = 1;
            record.ModeMetrics = {[]};
            tensor = mdemat.data.lowrank.restoreTt(record);
            test.verifyClass(full(tensor), 'single');
            test.verifyEqual(full(tensor), zeros(3, 1, 'single'));
            recovered = mdemat.data.lowrank.snapshotTt(tensor, axes=record.Axes, ...
                provenance=record.Provenance);
            test.verifyEqual(recovered, record);
        end

        function denseReferenceBudgetIsCheckedBeforeMaterialization(test)
            test.verifyError(@() ttSeparatedOperatorStudy(maxDenseEntries=1), ...
                'mdemat:lowrank:TTDenseBudgetExceeded');
        end
    end
end

function removeFile(file)
if isfile(file), delete(file); end
end
