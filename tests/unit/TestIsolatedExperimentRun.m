classdef TestIsolatedExperimentRun < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Real independent-process tests; no parallel-pool license is needed.
    methods (Test)
        function workerKeepsDesktopHeartbeatAndExactAcceptedValues(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',16,'finalTime',.004,'dt',.001)));
            owner=mdemat.application.experiment.ExperimentRun(request);
            test.addTeardown(@()delete(owner));
            original=owner.run();parentThreads=maxNumCompThreads();heartbeats=0;
            heartbeat=timer('ExecutionMode','fixedSpacing','Period',.05,'BusyMode','drop', ...
                'Name','MdeMat isolated test heartbeat','TimerFcn',@beat);
            test.addTeardown(@()releaseTimer(heartbeat));
            start(heartbeat);owner.queue(isolated=true,workerThreads=1);
            await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyGreaterThan(heartbeats,2);
            test.verifyEqual(owner.Result.Solution.Values,original.Solution.Values);
            test.verifyEqual(owner.Result.Solution.Time,original.Solution.Time);
            test.verifyEqual(owner.Result.Tables.Accuracy.LInf,original.Tables.Accuracy.LInf);
            test.verifyEqual(owner.WorkerInfo.ThreadLimit,1);
            test.verifyTrue(owner.WorkerInfo.ResultConsumed);
            test.verifyEqual(maxNumCompThreads(),parentThreads);
            test.verifyTrue(owner.ObservationReport.Worker.AcceptedResultInspectionOnly);
            test.verifyEqual(owner.ObservationReport.Worker.RequestedComputationThreads,1);
            awaitDirectoryCleanup(owner.WorkerInfo.Directory,30);
            test.verifyFalse(isfolder(owner.WorkerInfo.Directory),'The exited worker must reclaim its complete owned IPC directory.');
            function beat(~,~),heartbeats=heartbeats+1;end
        end
        function isolatedNumericalFailureKeepsItsOriginalIdentity(test)
            % The stationary native choices reject temporal refinement before
            % process creation. Then exercise real worker propagation
            % with a method alias rejected by the real kinetic Scheme owner.
            % Construct invalid input after the fixture's saved-data migration;
            % this assertion exercises the public request validator itself.
            invalid=exampleTestOptions("ellipticStudy");invalid.experiment="time";
            test.verifyError(@()mdemat.application.experiment.validateRequest("ellipticStudy",invalid), ...
                'mdemat:experiment:InvalidParameter');
            parameters=exampleTestOptions("beamRadiationExample", ...
                struct('integrator',"definitelyUnknownMethod"));
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("beamRadiationExample",parameters));
            test.addTeardown(@()delete(owner));
            owner.queue(isolated=true);await(owner,180);
            test.verifyEqual(owner.State,"FAILED");
            test.verifyEqual(owner.Error.Identifier,'mdemat:tools:environment:Config:InvalidValue');
            test.verifyNotEmpty(owner.Error.Report);test.verifyNotEmpty(owner.Error.Stack);
            test.verifyEmpty(owner.Result);test.verifyEmpty(owner.PartialResult);
        end
        function stopRetainsAnActualAcceptedBoundaryAndSourceReason(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',16,'finalTime',100,'dt',.001))));
            test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@stopAccepted);
            test.addTeardown(@()delete(listener));
            requested=false;owner.queue(isolated=true);await(owner,180);
            test.assertTrue(requested,'The parent must observe an accepted worker boundary before requesting stop.');
            test.assertEqual(owner.State,"PARTIAL",failureText(owner));
            test.verifyNotEmpty(owner.PartialResult);test.verifyEmpty(owner.Result);
            test.verifyGreaterThan(owner.PartialResult.Solution.Time,0);
            test.verifyLessThan(owner.PartialResult.Solution.Time,100);
            test.verifyEqual(owner.PartialResult.Solution.Time,owner.ObservationReport.Time);
            test.verifyFalse(owner.ObservationReport.SourceIdentity.Consistent);
            test.verifyEqual(owner.ObservationReport.SourceIdentity.ChangeReason,"Native test source-change signal");
            test.verifyEqual(owner.PartialResult.Report.Status,'PARTIAL');
            test.verifyEmpty(fieldnames(owner.Error));
            function stopAccepted(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'AcceptedStep')&& ...
                        owner.Progress.AcceptedStep>0&&~requested
                    requested=true;
                    owner.sourceChanged("examples/parabolic/heatExample.m",reason="Native test source-change signal");
                end
            end
        end
        function relativeUserOutputSurvivesJobCleanup(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            caller=pwd;target=fullfile(caller,'relative-output');
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample", ...
                struct('plot',false,'resolution',8,'finalTime',.002, ...
                'dt',.001,'outputDirectory',"relative-output")));
            test.addTeardown(@()delete(owner));
            owner.queue(isolated=true);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyEqual(pwd,caller);
            test.verifyEqual(owner.ObservationReport.Worker.WorkingDirectory,string(caller));
            awaitDirectoryCleanup(owner.WorkerInfo.Directory,30);
            test.verifyFalse(isfolder(owner.WorkerInfo.Directory));
            manifest=fullfile(target,'heat_manifest.json');test.assertTrue(isfile(manifest));
            restored=mdemat.utils.io.readTables(manifest);
            test.verifyEqual(restored,owner.Result.Tables);
        end
        function deletingAnActiveOwnerRequestsStopWithoutAParentMonitor(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',16,'finalTime',100,'dt',.001))));
            test.addTeardown(@()deleteIfValid(owner));
            owner.queue(isolated=true);started=tic;
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(started)<180
                pause(.05);owner.pollWorker();
                if isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>0,break;end
            end
            test.assertEqual(owner.State,"RUNNING",failureText(owner));
            test.assertGreaterThan(owner.Progress.AcceptedStep,0);
            directory=owner.WorkerInfo.Directory;delete(owner);
            awaitDirectoryCleanup(directory,30);
            test.verifyFalse(isfolder(directory),'The worker must stop and reclaim its job after its owner is deleted.');
        end
        function terminalResultsOwnOnlyIndependentParentFigures(test)
            % The established worker protocol transports accepted numerical
            % data; result views own figures in the inspecting parent process.
            foreign=figure('Visible','off','Name','Unrelated test figure');
            test.addTeardown(@()deleteIfGraphics(foreign));
            figures=findall(groot,'Type','figure');
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample", ...
                struct('plot',true,'resolution',8,'finalTime',.002,'dt',.001)));
            test.addTeardown(@()deleteIfValid(owner));
            owner.queue(isolated=true);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyFalse(owner.WorkerInfo.HasFigures);
            test.verifyEqual(findall(groot,'Type','figure'),figures, ...
                'Child handles must never be imported as local graphics.');
            test.verifyError(@()owner.showWorkerFigures(),'mdemat:experiment:WorkerFigures');
            owner.closeWorkerFigures(); % No worker figure means no foreign resource is closed.
            awaitDirectoryCleanup(owner.WorkerInfo.Directory,30);
            test.verifyFalse(isfolder(owner.WorkerInfo.Directory));
            accepted=owner.Result.Solution;
            presentation=mdemat.application.experiment.resultPresentation(owner.Result);
            view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
            test.assertNotEmpty(view);
            frame=mdemat.application.experiment.resultFrame(owner.Result,view);
            output=mdemat.application.experiment.plotResultView(owner.Result,view,visible="off");
            test.addTeardown(@()deleteIfValid(output.Owner));
            test.assertNumElements(output.Figures,1);
            test.verifyTrue(all(isgraphics(output.Figures,'figure')));
            test.verifyFalse(any(ismember(output.Figures,figures)));
            numeric=findall(output.Figures,'Tag','MdeMatNumeric');
            test.assertNumElements(numeric,1);
            test.verifyEqual(numeric.YData(:),frame.Data.Samples.Values(:));
            test.verifyEqual(frame.Data.Time,accepted.Time);
            test.verifyEqual(owner.Result.Solution,accepted, ...
                'Rendering retained data must leave every accepted mathematical value unchanged.');
            delete(output.Owner);
            test.verifyFalse(any(isgraphics(output.Figures)));
            test.verifyTrue(isgraphics(foreign));
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
    end
end

function await(owner,limit)
started=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(started)<limit
    pause(.05);owner.pollWorker();
end
if ismember(owner.State,["QUEUED","RUNNING"])
    owner.cancel();error('mdemat:test:WorkerTimeout','Independent worker did not finish within the test limit.');
end
end
function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end
function releaseTimer(value)
if ~isempty(value)&&isvalid(value),stop(value);delete(value);end
end
function awaitDirectoryCleanup(directory,limit)
started=tic;
while isfolder(directory)&&toc(started)<limit,pause(.05);end
end
function deleteIfValid(owner)
if isvalid(owner),delete(owner);end
end

function deleteIfGraphics(value)
if isgraphics(value),delete(value);end
end
