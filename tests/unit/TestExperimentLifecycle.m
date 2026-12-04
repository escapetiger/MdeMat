classdef TestExperimentLifecycle < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Real UI callbacks must not destroy a controller's active MATLAB stack.
    methods (Test)
        function queuedCloseCancelsAndReleasesOnlyOwnedResources(test)
            before=timerfindall('Name','MdeMat experiment');
            caller=figure('Visible','off','Name','Lifecycle caller');
            test.addTeardown(@()deleteIfValid(caller));
            app=mdemat.experiments(visible="off");window=app.Figure;
            test.addTeardown(@()releaseApp(app,window));
            app.selectExample("heatExample");run=app.runSelected(queued=false);
            test.addTeardown(@()deleteIfValid(run));
            observed=false;listener=addlistener(run,'Changed',@closeWhileQueued);
            test.addTeardown(@()deleteIfValid(listener));
            app.runSelected(isolated=false);test.verifyTrue(observed);
            test.verifyFalse(isvalid(app));test.verifyFalse(isgraphics(window));
            test.verifyTrue(isvalid(run));test.verifyEqual(run.State,"CANCELLED");
            test.verifyEmpty(run.ObservationErrors);test.verifyTrue(isgraphics(caller));
            remaining=timerfindall('Name','MdeMat experiment');
            if isempty(before),test.verifyEmpty(remaining);else,test.verifyEqual(remaining,before);end
            function closeWhileQueued(~,~)
                % Observe the real queue event before its timer starts.
                % Assertion callbacks themselves may yield MATLAB events;
                % a wall-clock race after queue() is not a lifecycle test.
                if run.State=="QUEUED"&&~observed
                    observed=true;app.close();
                end
            end
        end
        function runningCloseDefersDestructionUntilSafeReturn(test)
            caller=figure('Visible','off','Name','Accepted-close caller');test.addTeardown(@()deleteIfValid(caller));
            app=mdemat.experiments(visible="off");window=app.Figure;
            test.addTeardown(@()releaseApp(app,window));
            app.selectExample("ellipticStudy");
            app.setParameters(exampleTestOptions("ellipticStudy"));
            run=app.runSelected(isolated=false);
            % Settle the automatic local queue before installing the listener
            % for the one deliberate invocation exercised below.
            run.cancel();test.addTeardown(@()deleteIfValid(run));
            observed=false;validWhileRunning=false;hiddenWhileRunning=false;
            listener=addlistener(run,'Changed',@closeFromProgress);
            test.addTeardown(@()deleteIfValid(listener));
            runningBefore=nnz(startsWith(run.Log,"Running: "));
            lifecyclePhaseTrace("RunningCloseBeforeRun",run,app,observed);
            result=run.run();
            lifecyclePhaseTrace("RunningCloseAfterReturn",run,app,observed);
            test.verifyEqual(nnz(startsWith(run.Log,"Running: "))-runningBefore,1);
            test.verifyTrue(observed);test.verifyTrue(validWhileRunning);
            test.verifyTrue(hiddenWhileRunning);
            test.verifyFalse(isvalid(app));test.verifyFalse(isgraphics(window));
            test.verifyTrue(isvalid(run));test.verifyEqual(run.State,"PARTIAL");
            test.verifyEmpty(run.Result);test.verifyNotEmpty(run.PartialResult);
            test.verifyEqual(result,run.PartialResult);
            test.verifyEqual(result.Report.ObservationReport.Time,run.ObservationReport.Time);
            test.verifyEmpty(run.ObservationErrors);
            test.verifyTrue(isgraphics(caller));
            function closeFromProgress(~,~)
                if atAcceptedBoundary(run)&&~observed
                    observed=true;lifecyclePhaseTrace("AcceptedCloseBeforeClose",run,app,observed);app.close();
                    lifecyclePhaseTrace("AcceptedCloseAfterClose",run,app,observed);
                    validWhileRunning=isvalid(app)&&isvalid(run)&&run.State=="RUNNING";
                    hiddenWhileRunning=isgraphics(window)&&string(window.Visible)=="off";
                end
            end
        end
        function directDeleteDetachesTheWindowAndLetsItsInvocationReturn(test)
            caller=figure('Visible','off','Name','Accepted-delete caller');test.addTeardown(@()deleteIfValid(caller));
            app=mdemat.experiments(visible="off");window=app.Figure;
            test.addTeardown(@()releaseApp(app,window));
            app.selectExample("ellipticStudy");
            app.setParameters(exampleTestOptions("ellipticStudy"));
            run=app.runSelected(isolated=false);
            % Settle the automatic local queue before installing the listener
            % for the one deliberate invocation exercised below.
            run.cancel();test.addTeardown(@()deleteIfValid(run));
            observed=false;releasedDuringRun=false;controllerSurvived=false;
            listener=addlistener(run,'Changed',@deleteFromProgress);
            test.addTeardown(@()deleteIfValid(listener));
            runningBefore=nnz(startsWith(run.Log,"Running: "));
            result=run.run();
            test.verifyEqual(nnz(startsWith(run.Log,"Running: "))-runningBefore,1);
            test.verifyTrue(observed);test.verifyTrue(releasedDuringRun);
            test.verifyTrue(controllerSurvived);
            test.verifyFalse(isvalid(app));test.verifyFalse(isgraphics(window));
            test.verifyTrue(isvalid(run));test.verifyEqual(run.State,"PARTIAL");
            test.verifyEmpty(run.Result);test.verifyNotEmpty(run.PartialResult);
            test.verifyEqual(result,run.PartialResult);
            test.verifyEqual(result.Report.ObservationReport.Time,run.ObservationReport.Time);
            test.verifyEmpty(run.ObservationErrors);
            test.verifyTrue(isgraphics(caller));
            function deleteFromProgress(~,~)
                if atAcceptedBoundary(run)&&~observed
                    observed=true;delete(app);
                    releasedDuringRun=~isvalid(app)&&~isgraphics(window);
                    controllerSurvived=isvalid(run)&&run.State=="RUNNING"&&run.CancelRequested;
                end
            end
        end
        function stoppingAnAcceptedCaseShowsPartialAndExportsItsOwnReport(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            before=timerfindall;
            app=mdemat.experiments(visible="off");window=app.Figure;
            test.addTeardown(@()releaseApp(app,window));
            owned=setdiff(timerfindall,before);
            test.assertNumElements(owned,1);
            test.verifyEqual(string(owned.Name),"MdeMat workbench service");
            app.selectExample("diffusionStudy");app.setParameters(exampleTestOptions("diffusionStudy"));
            run=app.runSelected(isolated=false);run.cancel();test.addTeardown(@()deleteIfValid(run));
            observed=false;listener=addlistener(run,'Changed',@stopAfterAcceptance);
            test.addTeardown(@()deleteIfValid(listener));
            runningBefore=nnz(startsWith(run.Log,"Running: "));
            run.run();test.verifyEqual(nnz(startsWith(run.Log,"Running: "))-runningBefore,1);
            test.verifyTrue(observed);test.verifyEqual(run.State,"PARTIAL");
            test.verifyEmpty(run.Result);test.verifyNotEmpty(run.PartialResult);
            test.verifyEmpty(run.ObservationErrors);test.verifyGreaterThan(run.ObservationReport.AcceptedSteps,0);
            test.verifyGreaterThan(run.ObservationReport.RequestedCases,0);
            test.verifySubstring(string(app.Controls.Progress.Text),sprintf('Case %d/%d', ...
                run.ObservationReport.CompletedCases,run.ObservationReport.RequestedCases));
            test.verifyEqual(string(app.Controls.ResultSource.Value),"partial");
            test.verifySubstring(string(app.Controls.Status.Text),'accepted partial results retained');
            test.verifyNotEmpty(app.Controls.ReportTree.Children);
            file=fullfile(temp.Folder,'partial-report.json');app.exportReport(file);
            record=mdemat.utils.io.readRecord(file);
            test.verifyEqual(string(record.Schema),"MdeMat.scientificExperimentReport");
            test.verifyEqual(string(record.Status),"PARTIAL");
            test.verifyEqual(record.AcceptedTime,run.ObservationReport.Time);
            test.verifyEqual(record.Runtime.Experiment.AcceptedSteps,run.ObservationReport.AcceptedSteps);
            test.verifyFalse(isfield(record,'AcceptedResult'));
            rawFile=fullfile(temp.Folder,'partial-accepted.mat');app.exportSolution(rawFile);
            raw=mdemat.utils.io.readRecord(rawFile);
            test.verifyEqual(string(raw.Schema),"MdeMat.portableExampleResult");test.verifyFalse(raw.ResumeSupported);
            physical=run.PartialResult.Solution;
            test.assertTrue(isstruct(physical)&&isfield(physical,'Time')&& ...
                (isfield(physical,'U')||isfield(physical,'Values')));
            key='U';if ~isfield(physical,key),key='Values';end
            test.verifyEqual(raw.Result.Solution.(key),physical.(key));
            test.verifyEqual(raw.Result.Solution.Time,physical.Time);
            test.verifyEqual(setdiff(timerfindall,before),owned);
            app.showSelection();test.verifyEqual(app.Page,"selection");test.verifyEqual(run.State,"PARTIAL");
            app.close();test.verifyEmpty(setdiff(timerfindall,before));
            function stopAfterAcceptance(~,~)
                if run.State=="RUNNING"&&isfield(run.Progress,'AcceptedStep')&&run.Progress.AcceptedStep>0&&~observed
                    observed=true;callback=app.Controls.Cancel.ButtonPushedFcn;callback([],[]);
                end
            end
        end
    end
end
function releaseApp(app,window)
if isvalid(app),delete(app);end
if isgraphics(window),delete(window);end
end
function deleteIfValid(value)
if isvalid(value),delete(value);end
end
function yes=atAcceptedBoundary(run)
yes=run.State=="RUNNING"&&isfield(run.Progress,'Boundary')&& ...
    isfield(run.Progress.Boundary,'Kind')&& ...
    ismember(string(run.Progress.Boundary.Kind),["accepted","solved","case"]);
end

function lifecyclePhaseTrace(phase,run,app,observed)
% Optional tests-only trace with no explicit UI yield. Fields are sampled
% sequentially; native queued callbacks can interleave these observations.
file=getenv('MDEMAT_GUI_WORKER_PHASE_LOG');if isempty(file),return;end
persistent sequence
if isempty(sequence),sequence=0;end
sequence=sequence+1;
progress=run.Progress;boundary=struct('Kind',"",'Status',"",'Time',[]);
if isfield(progress,'Boundary')
    for name=["Kind","Status","Time"]
        if isfield(progress.Boundary,name),boundary.(name)=progress.Boundary.(name);end
    end
end
status="";if isfield(progress,'Status'),status=string(progress.Status);end
reason="";if isfield(run.ObservationReport,'Reason'),reason=string(run.ObservationReport.Reason);end
matches=false;if isvalid(app),matches=isequal(run,app.Controller);end
record=struct('Sequence',sequence,'Phase',string(phase),'SnapshotAtomic',false,'PID',feature('getpid'), ...
    'LocalTime',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'),'State',string(run.State), ...
    'CancelRequested',run.CancelRequested,'ControllerMatches',matches, ...
    'Isolated',run.WorkerInfo.Isolated,'ProgressStatus',status,'Boundary',boundary, ...
    'ObservationReason',reason,'CloseObserved',observed, ...
    'RunningLogCount',nnz(startsWith(run.Log,"Running: ")));
line=jsonencode(record);stream=fopen(file,'a');
if stream>=0,fprintf(stream,'%s\n',line);fclose(stream);
else,fprintf('GUI_LIFECYCLE_PHASE_WRITE_FAILED\n');end
fprintf('GUI_LIFECYCLE_PHASE %s\n',line);
end
