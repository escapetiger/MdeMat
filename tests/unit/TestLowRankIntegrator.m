classdef TestLowRankIntegrator < matlab.unittest.TestCase
    % Accepted factor tuples, mathematical decay, diagnostics and continuation.
    methods (Test)
        function fixedRankOwnsAcceptedClockAndFactors(test)
            F=initialField();rhs=@(~,X)X.withFactors(X.U,-.2*X.S,X.V);
            method=mdemat.common.lowrank.KslIntegrator();
            method.initialize(rhs,F,0);[value,info]=method.advance(.05);
            test.verifyEqual(method.Time,.05);test.verifyEqual(method.AcceptedSteps,1);
            test.verifyEqual(method.State.snapshot(),value.snapshot());
            test.verifyEqual(value.materialize(),exp(-.01)*F.materialize(),AbsTol=3e-11);
            test.verifyEqual(info.SplittingOrder,1);test.verifyFalse(info.TimeErrorEstimated);
            test.verifyEqual(method.Status,"READY");
        end

        function adaptiveDecayUsesEulerAndKeepsRankErrorSeparate(test)
            F=initialField();rhs=@(~,X)X.withFactors(X.U,-.2*X.S,X.V);
            method=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=0);
            [value,report]=method.solve(rhs,F,[0,.2],dt=.05);
            test.verifyEqual(value.materialize(),(.99)^4*F.materialize(),AbsTol=3e-13);
            test.verifyEqual(method.Time,.2);test.verifyEqual(method.AcceptedSteps,4);
            test.verifyEqual(report.Time,.2);test.verifyEqual(report.Times,[0,.05,.1,.15,.2],AbsTol=3e-17);
            test.verifyFalse(report.TimeErrorEstimated);test.verifyTrue(report.Completed);
            test.verifyEqual(method.Status,"COMPLETED");
            test.verifyNumElements(report.CompressionToleranceMet,5);
        end

        function scalarMomentAndSegmentHistorySurviveResume(test)
            F=initialField();left=ones(5,1);right=ones(4,1);
            rhs=@(~,X)X.withFactors(X.U,zeros(size(X.S)),X.V);
            method=mdemat.common.lowrank.EulerRetractionIntegrator(maxRank=1, ...
                leftMoment=left,rightMoment=right,preserveMoment=true,storeHistory=false);
            [~,partial,continuation]=method.solve(rhs,F,[0,.2],dt=.05,maxSteps=2);
            test.verifyEqual(partial.Time,.1);test.verifyFalse(partial.Completed);
            test.verifyTrue(partial.AllMomentTolerancesMet);test.verifyEqual(partial.InitialTime,0);
            [value,report]=method.solve(rhs,F,[0,.2],dt=.05,continuation=continuation);
            test.verifyEqual(report.InitialTime,.1);test.verifyTrue(report.Resumed);
            test.verifyEqual(method.AcceptedSteps,4);test.verifyEqual(report.Steps,2);
            test.verifyEqual(left'*value.materialize()*right,left'*F.materialize()*right,AbsTol=2e-12);
            test.verifyLessThanOrEqual(value.Rank,1);test.verifyTrue(report.AllMomentTolerancesMet);
        end

        function portableSnapshotRebindsRhsAndRejectsChangedMethod(test)
            F=initialField();rhs=@(~,X)X.withFactors(X.U,-.2*X.S,X.V);
            a=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=0);
            a.initialize(rhs,F,0,modelIdentity=struct('Equation','decay'));
            a.advance(.05);record=a.snapshot();a.advance(.1);
            b=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=0);
            b.restore(rhs,record,modelIdentity=struct('Equation','decay'));
            b.advance(.1);
            test.verifyEqual(b.State.materialize(),a.State.materialize(),AbsTol=2e-14);
            test.verifyEqual(b.AcceptedSteps,a.AcceptedSteps);
            wrong=mdemat.common.lowrank.EulerRetractionIntegrator(relativeTolerance=1e-3);
            test.verifyError(@()wrong.restore(rhs,record,modelIdentity=struct('Equation','decay')), ...
                'mdemat:lowrank:Snapshot');
            test.verifyEqual(wrong.Status,"UNINITIALIZED");
            b.reset();test.verifyEmpty(b.State);test.verifyEmpty(b.Time);
        end

        function callbacksSeeAcceptedStateAndFailureDoesNotCommit(test)
            F=initialField();method=mdemat.common.lowrank.EulerRetractionIntegrator();
            calls=0;before=F.snapshot();
            method.initialize(@fail,F,.2);
            test.verifyError(@()method.advance(.3),'mdemat:test:FactorCallback');
            test.verifyEqual(calls,1);test.verifyEqual(method.Time,.2);
            test.verifyEqual(method.State.snapshot(),before);test.verifyEqual(method.AcceptedSteps,0);
            test.verifyEqual(method.Status,"FAILED");
            function value=fail(~,~) %#ok<STOUT>
                calls=calls+1;test.verifyEqual(method.Time,.2);
                test.verifyEqual(method.State.snapshot(),before);
                error('mdemat:test:FactorCallback','Deliberate factor derivative failure.');
            end
        end

        function snapshotCountAndElapsedTimeMustAgreeWithoutChangingOldState(test)
            F=initialField();rhs=@(~,X)X.withFactors(X.U,zeros(size(X.S)),X.V);
            method=mdemat.common.lowrank.EulerRetractionIntegrator();
            method.initialize(rhs,F,.2);initial=method.snapshot();
            bad=initial;bad.Time=.3;
            test.verifyError(@()method.restore(rhs,bad),'mdemat:lowrank:Snapshot');
            test.verifyEqual(method.snapshot(),initial);
            method.advance(.35);accepted=method.snapshot();
            bad=accepted;bad.Time=bad.InitialTime;
            test.verifyError(@()method.restore(rhs,bad),'mdemat:lowrank:Snapshot');
            test.verifyEqual(method.snapshot(),accepted);
            restored=mdemat.common.lowrank.EulerRetractionIntegrator();
            restored.restore(rhs,accepted);
            test.verifyEqual(restored.snapshot(),accepted);
        end

        function observerFailureRetainsCommittedTupleAndRejectsReentry(test)
            F=initialField();method=mdemat.common.lowrank.EulerRetractionIntegrator();
            rhs=@(~,X)X.withFactors(X.U,zeros(size(X.S)),X.V);
            test.verifyError(@()method.solve(rhs,F,[0,.2],dt=.1,observer=@observe), ...
                'mdemat:test:FactorObserver');
            test.verifyEqual(method.Time,.1);test.verifyEqual(method.AcceptedSteps,1);
            saved=method.snapshot();test.verifyEqual(saved.Time,.1);
            function observe(event,~)
                test.verifyEqual(method.Time,event.Time);
                if strcmp(event.Kind,'accepted')
                    test.verifyError(@()method.reset(),'mdemat:lowrank:ReentrantSolve');
                    error('mdemat:test:FactorObserver','Deliberate output failure after commit.');
                end
            end
        end
    end
end

function F=initialField()
u=[ones(5,1)/sqrt(5),[-2;-1;0;1;2]/sqrt(10)];
v=[ones(4,1)/2,[-3;-1;1;3]/sqrt(20)];
F=mdemat.data.lowrank.MatrixFactors(u,diag([2,.25]),v,Axes=["x","v"]);
end
