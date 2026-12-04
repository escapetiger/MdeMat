classdef TestLowRankStageMethods < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function onlyTheSFlowIsChangedInTheRealKslStep(test)
            h=.1;F=mdemat.data.lowrank.MatrixFactors(1,2,1);
            rhs=@(~,field)field;
            standard=mdemat.common.lowrank.KslIntegrator();custom=KslExactSProbe();
            standard.initialize(rhs,F,0);custom.initialize(rhs,F,0);
            a=standard.advance(h);b=custom.advance(h);
            R4=@(z)1+z+z^2/2+z^3/6+z^4/24;
            test.verifyEqual(a.materialize(),2*R4(h)^2*R4(-h),AbsTol=5e-15);
            test.verifyEqual(b.materialize(),2*R4(h)^2*exp(-h),AbsTol=5e-15);
            test.verifyEqual(custom.SCalls,1);test.verifyEqual(custom.AcceptedSteps,1);
            record=custom.snapshot();restored=KslExactSProbe();restored.restore(rhs,record);
            restored.advance(2*h);test.verifyEqual(restored.SCalls,1);
            test.verifyError(@()standard.restore(rhs,record),'mdemat:lowrank:Snapshot');
        end
        function intermediateFailureKeepsTheAcceptedFactorTuple(test)
            F=mdemat.data.lowrank.MatrixFactors(1,2,1);method=KslFailureProbe();
            method.initialize(@(~,x)x,F,.2);before=method.snapshot();
            test.verifyError(@()method.advance(.3),'mdemat:test:KslStageFailure');
            test.verifyEqual(method.snapshot(),before);test.verifyEqual(method.AcceptedSteps,0);
        end
        function actualAdaptiveMomentStageIsUsedAfterCompression(test)
            F=mdemat.data.lowrank.MatrixFactors(eye(2),diag([1,.1]),eye(2));
            method=EulerMomentProbe(maxRank=1,relativeTolerance=.2, ...
                leftMoment=ones(2,1),rightMoment=ones(2,1),preserveMoment=true);
            [value,report]=method.solve(@(~,x)x.withFactors(x.U,zeros(2),x.V),F,[0,.1],dt=.1);
            test.verifyEqual(method.CorrectionCalls,1);test.verifyEqual(sum(value.materialize(),'all'),1.1,AbsTol=2e-14);
            test.verifyEqual(report.CompressionDiscardedNorms(end),.1,AbsTol=2e-14);
            test.verifyFalse(report.TimeErrorEstimated);
        end
        function oldBuiltinSnapshotMapsOnlyToTheMatchingConcreteAlgorithm(test)
            F=mdemat.data.lowrank.MatrixFactors(1,2,1);
            method=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=0);
            method.initialize(@(~,x)x,F,0);method.advance(.1);old=method.snapshot();
            old.Version=1;old.MethodIdentity=old.MethodIdentity.Configuration;
            restored=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=0);
            restored.restore(@(~,x)x,old);test.verifyEqual(restored.State.materialize(),2.2,AbsTol=1e-14);
            custom=EulerMomentProbe(relativeTolerance=0);
            test.verifyError(@()custom.restore(@(~,x)x,old),'mdemat:lowrank:Snapshot');
        end
    end
end
