classdef TestRankEvolutionDiagnostics < matlab.unittest.TestCase
    methods (Test)
        function boundedRankAdaptivityReportsCompressionWithoutInventingTimeError(test)
            initial = mdemat.data.lowrank.MatrixFactors([1; 0], 1, [1; 0]);
            forcing = mdemat.data.lowrank.MatrixFactors([0; 1], 1, [0; 1]);
            [actual, report] = mdemat.common.lowrank.evolveAdaptive(initial, @(~,~) forcing, ...
                [0, 1], 0.1, RelativeTolerance=0, MaxRank=1, maxSteps=1, storeHistory=false);
            test.verifyEqual(actual.materialize(), initial.materialize(), AbsTol=1e-14);
            test.verifyEqual(report.Time, 0.1); test.verifyEqual(report.Steps, 1);
            test.verifyFalse(report.Completed); test.verifyFalse(report.StoredHistory);
            test.verifyEqual(report.CompressionDiscardedNorms, 0.1, AbsTol=2e-15);
            test.verifyEqual(report.MomentCorrectionNorms, 0);
            test.verifyEqual(report.RepresentationChangeBounds, report.CompressionDiscardedNorms);
            test.verifyFalse(report.CompressionToleranceMet); test.verifyTrue(report.RankLimitReached);
            test.verifyFalse(report.AllCompressionTolerancesMet); test.verifyTrue(report.AnyRankLimitReached);
            test.verifyFalse(report.TimeErrorEstimated);
        end

        function fixedRankHasAnExplicitBoundedStepContract(test)
            initial = mdemat.data.lowrank.MatrixFactors([1; 0], 1, [1; 0]);
            [actual, report] = mdemat.common.lowrank.evolveFixedRank(initial, @(~,F) F, [0, 1], 0.1, maxSteps=0);
            test.verifyEqual(actual.materialize(), initial.materialize(), AbsTol=1e-14);
            test.verifyEqual(report.Steps, 0); test.verifyEqual(report.Time, 0);
            test.verifyFalse(report.Completed); test.verifyFalse(report.TimeErrorEstimated);
        end

        function factorRhsCannotChangeThePhysicalMetric(test)
            initial = mdemat.data.lowrank.MatrixFactors([1; 0], 1, [1; 0]);
            other = mdemat.data.lowrank.MatrixFactors([1; 0], 1, [1; 0], LeftMetric=2*eye(2));
            test.verifyError(@() mdemat.common.lowrank.evolveAdaptive(initial, @(~,~) other, [0, 1], 0.1), ...
                'mdemat:ode:FactorRhs');
            test.verifyError(@() mdemat.common.lowrank.evolveFixedRank(initial, @(~,~) other, [0, 1], 0.1), ...
                'mdemat:ode:FactorRhs');
        end
    end
end
