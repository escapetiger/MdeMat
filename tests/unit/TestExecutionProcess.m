classdef TestExecutionProcess < matlab.unittest.TestCase
    methods (TestClassSetup)
        function legacyProbePath(test)
            root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root,'tests','unit','fixtures','runtime')));
        end
    end
    methods (Test)
        function staticNumericalFinishAndCleanupAreIndependentOfOutput(test)
            released=0;
            algorithm=struct('Prepare',@(~)3,'Solve',@solveKernel, ...
                'Finish',@finishKernel,'Release',@release);
            [u,r]=mdemat.common.execution.solve(2,algorithm);
            test.verifyEqual(u,7);test.verifyEqual(r.Status,'COMPLETED');
            test.verifyEqual(r.InnerReport.Residual,0);test.verifyEqual(released,1);
            function [v,info]=solveKernel(p,w)
                v=p*w;info=struct('Residual',0);
            end
            function [v,info]=finishKernel(~,v,~,info)
                v=v+1;
            end
            function release(~)
                released=released+1;
            end
        end

        function fixedGridAvoidsRoundedExtraTailAndPreservesMatrixLayout(test)
            process=struct('Advance',@addStep);
            initial=[1,2;3,4];
            [u,r,c]=mdemat.common.execution.evolve([],initial,[0,.9],process, ...
                stepSize=.3,history=true);
            test.verifyEqual(r.AcceptedSteps,3);test.verifyEqual(u,initial+.9,AbsTol=3e-15);
            test.verifyEqual(r.History.Time,[0;.3;.6;.9],AbsTol=eps);
            test.verifyEqual(c.Time,.9);test.verifyEqual(c.State,u);
        end

        function resumeWithoutPrepareRetainsMethodMemoryAndOriginalGrid(test)
            process=struct('Advance',@remember);
            [~,partial,c]=mdemat.common.execution.evolve([],0,[1,2],process, ...
                stepSize=.3,maxAcceptedSteps=2);
            [u,r,c2]=mdemat.common.execution.evolve([],0,[1,2],process, ...
                stepSize=.3,continuation=c);
            test.verifyEqual(partial.Status,'PARTIAL');test.verifyEqual(r.AcceptedSteps,2);
            test.verifyEqual(c2.MethodState,4);test.verifyEqual(c2.NominalIndex,4);
            test.verifyEqual(u,10);test.verifyEqual(c2.Time,2);
            function [v,w,info]=remember(~,v,~,w)
                if isempty(w),w=0;end
                w=w+1;v=v+w;info=struct('Accepted',true);
            end
        end

        function rejectionDoesNotCommitCandidateOrWorkspace(test)
            process=struct('Advance',@retry,'SupportsRejection',true);
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,1],process, ...
                stepSize=1,schedule="adaptive",history=true);
            test.verifyEqual(u,1,AbsTol=eps);test.verifyEqual(r.RejectedSteps,1);
            test.verifyEqual(r.AcceptedSteps,4);test.verifyEqual(c.MethodState,4);
            test.verifyEqual(r.History.Time,[0;.25;.5;.75;1]);
            function [v,w,info]=retry(~,v,ends,w)
                if isempty(w),w=0;end
                h=diff(ends);w=w+1;
                if h>.25
                    v=100;w=100;info=struct('Accepted',false,'NextStepSize',.25);
                else
                    v=v+h;info=struct('Accepted',true,'NextStepSize',.25);
                end
            end
        end

        function partialSkipsNumericalFinishAndZeroIntervalFinishes(test)
            finished=0;released=0;
            process=struct('Advance',@addStep,'Finish',@finish,'Release',@release);
            [u,r]=mdemat.common.execution.evolve([],0,[0,1],process,stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(u,.1);test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(finished,0);
            [u,r]=mdemat.common.execution.evolve([],2,[1,1],process,stepSize=.1);
            test.verifyEqual(u,3);test.verifyEqual(r.AcceptedSteps,0);test.verifyEqual(finished,1);
            test.verifyEqual(released,2);
            function [v,info]=finish(~,v,~,info)
                finished=finished+1;v=v+1;
            end
            function release(~)
                released=released+1;
            end
        end

        function observationFailureKeepsAcceptedValueAndReturnableContinuation(test)
            process=struct('Advance',@addStep);
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,1],process, ...
                stepSize=.1,observer=@failAccepted,onFailure="return");
            test.verifyEqual(u,.1);test.verifyEqual(c.Time,.1);
            test.verifyEqual(r.Status,'FAILED');test.verifyEqual(r.Error.Identifier,'mdemat:test:Observer');
            test.verifyEqual(r.AcceptedSteps,1);test.verifyTrue(r.ContinuationAvailable);
            function failAccepted(event,~)
                if strcmp(event.Kind,'accepted'),error('mdemat:test:Observer','Deliberate observation failure.');end
            end
        end

        function explicitOutputContinueRecordsFailuresWithoutLosingSteps(test)
            process=struct('Advance',@addStep);
            [u,r]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,observer=@fail,onOutputFailure="continue");
            test.verifyEqual(u,.2);test.verifyEqual(r.Status,'COMPLETED');
            test.verifyNumElements(r.OutputErrors,4);
            function fail(~,~)
                error('mdemat:test:Output','Deliberate output failure.');
            end
        end

        function checkpointRunsOnlyAfterAcceptedCommit(test)
            times=[];
            process=struct('Advance',@addStep);
            [~,r]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,checkpoint=@store);
            test.verifyEqual(times,[.1,.2]);test.verifyEqual(r.Status,'COMPLETED');
            function store(c)
                test.verifyEqual(c.State,c.Time);times(end+1)=c.Time;
            end
        end

        function invalidContinuationAndCapabilityFailBeforeNumericalMutation(test)
            calls=0;process=struct('Advance',@advance);
            test.verifyError(@()mdemat.common.execution.evolve([],0,[0,1],process, ...
                stepSize=.1,schedule="adaptive"),'mdemat:execution:RejectionCapability');
            test.verifyEqual(calls,0);
            [~,~,c]=mdemat.common.execution.evolve([],0,[0,1],process,stepSize=.1,maxAcceptedSteps=1);
            c.Time=.2;
            test.verifyError(@()mdemat.common.execution.evolve([],0,[0,1],process, ...
                stepSize=.1,continuation=c),'mdemat:execution:InvalidContinuation');
            test.verifyEqual(calls,1);
            function [v,w,info]=advance(~,v,ends,w)
                calls=calls+1;v=v+diff(ends);info=struct('Accepted',true);
            end
        end

        function scaleAndOffsetIntervalsHaveNoUnitOneTimeFloor(test)
            process=struct('Advance',@addStep);
            [u,r]=mdemat.common.execution.evolve([],0,[0,1e-290],process,stepSize=1e-291);
            test.verifyEqual(r.AcceptedSteps,10);test.verifyEqual(u/1e-290,1,AbsTol=3e-15);
            test.verifyError(@()mdemat.common.execution.evolve([],0,[1e20,1e20+1e6], ...
                process,stepSize=1),'mdemat:execution:NoTimeProgress');
        end

        function acceptedOnlyOwnerProposalsPreserveVariableStepsAndOneClock(test)
            committed=0;commits=0;
            process=struct('Propose',@propose,'Advance',@advance, ...
                'DelegatedClock',@readClock,'Mutable',true);
            [u,r]=mdemat.common.execution.evolve([],0,[0,.3],process, ...
                stepSize=1,schedule="owner",history=true);
            test.verifyEqual(u,.3);test.verifyEqual(r.AcceptedSteps,2);test.verifyEqual(commits,2);
            test.verifyEqual(r.History.Time,[0;.1;.3]);
            function endpoint=propose(~,~,time,~)
                if time==0,endpoint=.1;else,endpoint=.3;end
            end
            function [v,w,info]=advance(~,v,ends,w)
                v=v+diff(ends);committed=ends(2);commits=commits+1;
                info=struct('Accepted',true);
            end
            function value=readClock(~)
                value=committed;
            end
        end

        function delegatedClockMismatchCannotReturnAnUnsafeContinuation(test)
            process=struct('Propose',@(~,~,t,~)t+.1,'Advance',@addStep, ...
                'DelegatedClock',@(~)0,'Mutable',true);
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=1,schedule="owner",onFailure="return");
            test.verifyEmpty(u);test.verifyEmpty(fieldnames(c));test.verifyFalse(r.ContinuationAvailable);
            test.verifyEqual(r.Error.Identifier,'mdemat:execution:DelegatedClock');
            test.verifyEqual(r.FinalTime,0);test.verifyEqual(r.AcceptedSteps,0);
        end

        function captureSeparatesMethodMemoryBeforeResourceRelease(test)
            released=0;
            process=struct('Prepare',@prepare,'Advance',@advance,'Capture',@(w)w.Count,'Release',@release);
            [~,~,c]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(c.MethodState,1);test.verifyEqual(released,1);
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,.2],process,stepSize=.1,continuation=c);
            test.verifyEqual(c.MethodState,2);test.verifyEqual(u,.2);test.verifyEqual(released,2);
            test.verifyEqual(r.Status,'COMPLETED');
            function w=prepare(~,~,~,saved)
                if isempty(saved),saved=0;end
                w=struct('Count',saved,'Timer',mdemat.utils.analyze.Timer());
            end
            function [v,w,info]=advance(~,v,ends,w)
                w.Count=w.Count+1;v=v+diff(ends);info=struct('Accepted',true);
            end
            function release(w)
                w.Timer.reset();released=released+1;
            end
        end

        function mutableCarrierSnapshotsAreIndependentAndExplicitlyRestored(test)
            initial=mdemat.custom.execution.State();initial.setDof('X',0);
            process=struct('Advance',@advance,'Mutable',true, ...
                'CaptureState',@(s)s.snapshot(),'RestoreState',@mdemat.custom.execution.State.fromRecord);
            [~,r,c]=mdemat.common.execution.evolve([],initial,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            initial.setDof('X',99);
            test.verifyEqual(c.State.dofs.X,.1);test.verifyTrue(r.ContinuationAvailable);
            [final,r]=mdemat.common.execution.evolve([],initial,[0,.2],process, ...
                stepSize=.1,continuation=c);
            test.verifyEqual(final.Dofs.X,.2);test.verifyEqual(c.State.dofs.X,.1);
            test.verifyEqual(r.Status,'COMPLETED');
            function [v,w,info]=advance(~,v,ends,w)
                v.setDof('X',v.Dofs.X+diff(ends));info=struct('Accepted',true);
            end
        end

        function legacyComputeAndRunShareNumericalCompletion(test)
            process=TestExecutionProcessFinalizeProbe();
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            state=mdemat.custom.execution.SpatialState(space);
            partial=mdemat.custom.execution.compute(process,state,maxSteps=0);
            test.verifyFalse(partial.execution.completed);test.verifyEqual(process.CompletionCount,0);
            % A constant field has zero higher modal coefficients. Finalize
            % adds one to each coefficient, not one to each physical sample.
            expected=partial.state.Dofs.U+1;
            completed=mdemat.custom.execution.compute(process,partial.state,resume=true);
            test.verifyTrue(completed.execution.completed);test.verifyEqual(process.CompletionCount,1);
            test.verifyEqual(completed.state.Dofs.U,expected,AbsTol=3e-14);
            state=mdemat.custom.execution.SpatialState(space);
            [state,report]=process.run(state);
            test.verifyEqual(report.Status,'COMPLETED');test.verifyEqual(process.CompletionCount,2);
            test.verifyEqual(state.Dofs.U,expected,AbsTol=3e-14);
        end

        function mutableCompletionFailurePreservesOnlyIndependentAcceptedCapture(test)
            initial=mdemat.custom.execution.State();initial.setDof('X',0);
            process=struct('Advance',@advance,'Mutable',true,'Finish',@failFinish, ...
                'CaptureState',@(s)s.snapshot(),'RestoreState',@mdemat.custom.execution.State.fromRecord);
            [u,r,c]=mdemat.common.execution.evolve([],initial,[0,.1],process, ...
                stepSize=.1,onFailure="return");
            test.verifyEmpty(u);test.verifyEqual(r.Status,'FAILED');test.verifyEqual(r.Stage,'Finish');
            test.verifyEqual(r.Error.Identifier,'mdemat:test:Completion');
            test.verifyTrue(r.ContinuationAvailable);test.verifyEqual(c.State.dofs.X,.1);
            test.verifyFalse(r.StateAvailable);
            test.verifyEqual(initial.Dofs.X,999);
            algorithm=struct('Solve',@staticSolve,'Finish',@failFinish);
            [u,r]=mdemat.common.execution.solve(initial,algorithm,onFailure="return");
            test.verifyEmpty(u);test.verifyEqual(r.Error.Identifier,'mdemat:test:Completion');
            function [v,w,info]=advance(~,v,ends,w)
                v.setDof('X',v.Dofs.X+diff(ends));info=struct('Accepted',true);
            end
            function [v,inner]=staticSolve(v,~)
                inner=struct();
            end
            function [v,inner]=failFinish(~,v,~,~)
                v.setDof('X',999);error('mdemat:test:Completion','Mutated completion failed.');
            end
        end
    end
end

function [value,work,info]=addStep(~,value,endpoints,work)
value=value+diff(endpoints);info=struct('Accepted',true);
end
