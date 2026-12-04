classdef TestExecutionLifecycleRepairs < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixturePaths(test)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','unit','fixtures','runtime')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','numerical')));
        end
    end
    methods (Test)
        function repeatComputeIsFreshAndResumeIsExplicit(test)
            [scheme,state] = controlled();
            first = mdemat.custom.execution.compute(scheme,state);
            expected = first.state.Dofs;
            repeated = mdemat.custom.execution.compute(scheme,state);
            test.verifyEqual(repeated.state.Dofs,expected);
            test.verifyEqual(repeated.execution.steps,2); test.verifyEqual(repeated.times,[0,0.1,0.2],AbsTol=eps);
            partial = mdemat.custom.execution.compute(scheme,state,maxSteps=1);
            test.verifyFalse(partial.execution.completed);
            resumed = mdemat.custom.execution.compute(scheme,partial.state,resume=true);
            test.verifyTrue(resumed.execution.completed); test.verifyTrue(resumed.execution.resumed);
            test.verifyEqual(resumed.execution.steps,1);
            test.verifyEqual(resumed.times,[0.1,0.2],AbsTol=eps);
            test.verifyEqual(resumed.state.Dofs,expected,AbsTol=3e-14);
        end

        function graphicsFailureSeesAnAcceptedStateAndClock(test)
            scheme = ObservationSchemeProbe(); state = smallState();
            panel = struct('Mode','custom','RenderFn',@failAcceptedFrame);
            session = mdemat.utils.visual.Visualizer(struct('Name','controlled','Size',[1,1],'Panels',panel),visible="off");
            test.addTeardown(@() session.finalize(force=true));
            scheme.setObserver('visualizer',session);
            scheme.setObservation('plot',struct('PointsPerDimension',2,'Components',struct('U',1), ...
                'Modes',{{'1d'}},'DatasetTypes',struct('NUMERIC','numeric')));
            test.verifyError(@() scheme.run(state),'mdemat:test:AcceptedGraphicsFailure');
            test.verifyEqual(scheme.TDisc.Time.Now,0.1,AbsTol=eps);
            values = state.XDisc.eval(state.XDisc.Element.Volume.Nodes,state.Dofs.U);
            test.verifyEqual(values,0.1*ones(size(values)),AbsTol=2e-14);
            test.verifyEqual(scheme.LastRunReport.AcceptedStep,1);
            test.verifyEqual(scheme.LastRunReport.ErrorIdentifier,'mdemat:test:AcceptedGraphicsFailure');
        end

        function terminalReportAndOriginalFailureAreImmutable(test)
            tracker = mdemat.custom.execution.runtimeReport(struct('MemoryEnabled',false));
            report = tracker.finish('FAILED','mdemat:test:Original','Original diagnostic');
            test.verifyEqual(tracker.finish('COMPLETED'),report);
            test.verifyEqual(tracker.snapshot(),report);
            test.verifyError(@() tracker.accepted(1,1),'mdemat:execution:RuntimeFinished');
            test.verifyError(@() tracker.phase('Integration'),'mdemat:execution:RuntimeFinished');
            test.verifyEqual(tracker.snapshot(),report);
        end

        function unavailableInitialMemoryIsNotRelabeledAsStart(test)
            stamp = 0; calls = 0;
            tracker = mdemat.custom.execution.runtimeReport( ...
                struct('MemoryEnabled',true,'UpdateInterval',0,'MemoryInterval',0), ...
                initialTime=0,finalTime=1,clock=@readClock,memorySampler=@sample);
            tracker.phase('Initialization',true); stamp = 1;
            tracker.accepted(1,0.1); report = tracker.finish('PARTIAL');
            test.verifyFalse(report.Memory.StartAvailable); test.verifyTrue(isnan(report.Memory.StartBytes));
            test.verifyEqual(report.Memory.FirstAvailableBytes,100);
            test.verifyEqual(report.Memory.FirstAvailableElapsedSeconds,1);
            function value = readClock()
                value = stamp;
            end
            function value = sample()
                calls = calls+1;
                if calls == 1, value = struct('Available',false,'Bytes',NaN,'Reason','initial unavailable');
                else, value = struct('Available',true,'Bytes',100,'Reason','');
                end
            end
        end

        function callbacksCannotReplaceBindingsOrLoadStateDuringRun(test)
            for operation = 1:5
                [scheme,state] = controlled();
                scheme.setObservation('runtime',struct('MemoryEnabled',false,'UpdateInterval',0,'Callback',@mutate));
                [state,report] = scheme.run(state);
                test.verifyEqual(report.Status,'COMPLETED');
                test.verifyEqual(report.ObserverStatus,'FAILED');
                test.verifyEqual(report.ObservationErrors(1).Identifier,'mdemat:execution:ReentrantMutation');
            end
            function mutate(~)
                switch operation
                    case 1, scheme.setObserver('visualizer',[]);
                    case 2, scheme.setObservation('plot',struct('Modes',{{}}));
                    case 3, scheme.setDerived('temporary',1);
                    case 4, scheme.load(config=struct());
                    case 5, scheme.loadCkptState('not-read-during-run.mat',state);
                end
            end
        end

        function resumeWritesOnlyNewAcceptedCheckpoints(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            [scheme,state] = controlled(struct('ckptDir',temporary.Folder,'ckptTimeStamps',[0.1,0.2]));
            partial = mdemat.custom.execution.compute(scheme,state,maxSteps=1);
            filename = fullfile(temporary.Folder,'ckpt_state_step000000001.mat');
            scheme.saveCheckpoint(filename,partial.state,omitCallbacks=true);
            before = mdemat.utils.io.readRecord(filename);
            [~,report] = scheme.run(partial.state,resume=true);
            test.verifyEqual(mdemat.utils.io.readRecord(filename),before);
            test.verifyTrue(isfile(fullfile(temporary.Folder,'ckpt_state_step000000002.mat')));
            test.verifyEqual(report.CheckpointSchedule.WrittenTimes,0.2,AbsTol=eps);
            test.verifyEqual(report.CheckpointSchedule.SkippedRestoredTimes,0.1,AbsTol=eps);
            test.verifyEmpty(report.CheckpointSchedule.MissedTimes);
        end

        function offGridCheckpointRequestsHaveAnExplicitMissedRecord(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            [scheme,state] = controlled(struct('ckptDir',temporary.Folder,'ckptTimeStamps',0.05));
            [~,report] = scheme.run(state);
            test.verifyEqual(report.CheckpointSchedule.MissedTimes,0.05);
            test.verifyEmpty(report.CheckpointSchedule.WrittenTimes);
        end

        function generatedLayoutsRebindButExplicitLayoutsRemainOwnedByCaller(test)
            scheme = mdemat.application.hyperbolic.UwdgScheme(config=struct('advection',0, ...
                'ic',@(x) [ones(1,size(x,2));2*ones(1,size(x,2))],'dt',0.1,'cfl',[],'tFinal',0));
            state = smallState(); session = mdemat.utils.visual.Visualizer(visible="off");
            test.addTeardown(@() session.finalize(force=true));
            scheme.setObserver('visualizer',session);
            scheme.setObservation('plot',struct('PointsPerDimension',2,'Components',struct('U',1),'Modes',{{'1d'}}));
            scheme.run(state); test.verifyEqual(session.Layouts.Panels.ComponentId,1);
            scheme.setObservation('plot',struct('Components',struct('U',2)));
            scheme.run(state); test.verifyEqual(session.Layouts.Panels.ComponentId,2);
            explicit = struct('Name','caller','Size',[1,1], ...
                'Panels',struct('Mode','1d','Field','U','ComponentId',2,'DatasetIds',"NUMERIC"));
            session.setLayouts(explicit);
            scheme.setObservation('plot',struct('Components',struct('U',[1,2])));
            scheme.run(state); test.verifyEqual(session.Layouts.Name,"caller");
            test.verifyEqual(session.Layouts.Panels.ComponentId,2);
        end

        function assessmentCannotReenterItsOwningStudy(test)
            [scheme,state] = controlled();
            scheme.setObservation('analysis',struct('PointsPerDimension',2,'NLevels',2, ...
                'Components',struct('U',1),'Exacts',struct('U',@reference)));
            test.verifyError(@() scheme.converge(state),'mdemat:execution:ReentrantRun');
            report = scheme.LastStudyReport;
            test.verifyEqual(report.Status,'FAILED'); test.verifyEqual(report.FailurePhase,'Assessment');
            test.verifyEqual(report.ActualSolves,1); test.verifyEqual(numel(report.Levels),1);
            function values = reference(x)
                scheme.run(smallState());
                values = zeros(1,size(x,2));
            end
        end
    end
end

function [scheme,state] = controlled(patch)
if nargin < 1, patch = struct(); end
config = struct('advection',0,'ic',@(x) ones(1,size(x,2)),'dt',0.1,'cfl',[],'tFinal',0.2);
names = fieldnames(patch);
for index = 1:numel(names), config.(names{index}) = patch.(names{index}); end
scheme = RuntimeSchemeProbe(config); state = smallState();
end
function state = smallState()
space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4), ...
    mdemat.common.fem.orthotopeExpansion(1, 1));
state = mdemat.custom.execution.SpatialState(space);
end
function artists = failAcceptedFrame(~,datasets)
if any(datasets.NUMERIC.Data.U.Values > 0,'all')
    error('mdemat:test:AcceptedGraphicsFailure','Deliberate rendering failure after numerical acceptance.');
end
artists = gobjects(0,1);
end
