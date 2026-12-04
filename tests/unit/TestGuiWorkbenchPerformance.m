classdef TestGuiWorkbenchPerformance < matlab.unittest.TestCase
    % Verify reduced UI work without substituting a different numerical path.
    methods (Test)
        function oneWindowOwnsOneCoalescingServiceTimer(test)
            before=timerfindall;
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            owned=setdiff(timerfindall,before);
            test.verifyNumElements(owned,1);
            test.verifyEqual(string(owned.Name),"MdeMat workbench service");
            test.verifyEqual(string(owned.BusyMode),"drop");
            test.verifyEqual(string(owned.ExecutionMode),"fixedSpacing");
            test.verifyEmpty(app.Controller);
            app.close();
            test.verifyEmpty(setdiff(timerfindall,before));
        end

        function unchangedSourceProbesPreserveEditorsAndSkipSchemaReconciliation(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("anisotropicEllipticExample");
            app.setParameters(struct('method',"h1",'resolution',3));
            controls={app.Controls.Editor,app.Controls.Editor.controls("method").Input};
            values=app.parameters();before=app.InterfaceStatistics;stamp=app.SourceStatus.Stamp;
            for iteration=1:3,app.refreshSource();end
            test.verifyEqual(app.InterfaceStatistics.SourceChecks-before.SourceChecks,3);
            test.verifyEqual(app.InterfaceStatistics.SourceUnchangedSkips-before.SourceUnchangedSkips,3);
            test.verifyEqual(app.SourceStatus.Stamp,stamp);
            test.verifyEqual(app.parameters(),values);
            test.verifyEqual({app.Controls.Editor,app.Controls.Editor.controls("method").Input},controls);
            test.verifyEqual(app.InterfaceStatistics.Presentations,before.Presentations);
            app.refreshSource(force=true);
            test.verifyEqual(app.InterfaceStatistics.SourceChecks-before.SourceChecks,4);
            test.verifyEqual(app.InterfaceStatistics.SourceUnchangedSkips-before.SourceUnchangedSkips,3);
            test.verifyEqual(app.SourceStatus.Stamp,stamp);
            test.verifyEqual(app.parameters(),values);
        end

        function sourceNotificationsObserveNewDirectoriesAndCloseTheirOwnedPoller(test)
            threads=watchThreads();root=mdemat.utils.environment.toolboxRoot();
            folder=string(tempname(fullfile(root,'examples')));test.addTeardown(@()removeWatchFolder(folder));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            mode=app.sourceWatchStatus();test.verifyTrue(ismember(mode.Mode,["events","scan"]));
            if mode.Active,test.verifyGreaterThan(mode.RegisteredDirectories,3);end
            stamp=app.SourceStatus.Stamp;mkdir(folder);
            file=fullfile(folder,'watchProbe.m');stream=fopen(file,'w');test.assertGreaterThanOrEqual(stream,0);
            fprintf(stream,'function value=watchProbe()\nvalue=1;\nend\n');fclose(stream);
            waitUntil(@()app.SourceStatus.Stamp~=stamp,8);
            test.verifyNotEqual(app.SourceStatus.Stamp,stamp);
            stamp=app.SourceStatus.Stamp;movefile(folder,folder+"_renamed");folder=folder+"_renamed";
            waitUntil(@()app.SourceStatus.Stamp~=stamp,8);
            test.verifyNotEqual(app.SourceStatus.Stamp,stamp);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
            app.close();waitUntil(@()isempty(setdiff(watchThreads(),threads)),5);
            test.verifyEmpty(setdiff(watchThreads(),threads));
        end
        function repeatedResultSelectionAndTableVisitsReuseBoundedPreview(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("poissonExample");
            app.setParameters(struct('method',"fdm",'resolution',[5,4]));
            run=app.runSelected(queued=false);test.addTeardown(@()release(run));
            test.verifyEqual(run.State,"COMPLETED");
            accepted=run.Result.Solution;tableBefore=app.Controls.Table.Data;
            test.verifyNotEmpty(tableBefore);
            stats=app.InterfaceStatistics;
            resultCallback=app.Controls.ResultSource.ValueChangedFcn;
            tableCallback=app.Controls.Tables.ValueChangedFcn;
            for iteration=1:4,resultCallback([],[]);tableCallback([],[]);end
            test.verifyEqual(app.InterfaceStatistics.TablePreviews,stats.TablePreviews);
            test.verifyEqual(app.InterfaceStatistics.Presentations,stats.Presentations);
            test.verifyEqual(app.InterfaceStatistics.ReportNodes,stats.ReportNodes);
            test.verifyEqual(app.Controls.Table.Data,tableBefore);
            test.verifyEqual(run.Result.Solution,accepted);
            app.selectExample("heatExample");
            test.verifyEqual(string(app.Controls.ResultSource.Value),"none");
            test.verifyEqual(string(app.Controls.ShowFigures.Enable),"off");
        end

        function displayBudgetIsExecutionDataAndRoundtripsWithLegacyDefaults(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.Controls.WorkerThreads.Value=2;app.Controls.PlotBudget.Value=32000;
            test.verifyFalse(isfield(app.parameters(),'MaxPlotPoints'));
            file=fullfile(temporary.Folder,'execution.json');app.saveConfiguration(file);
            saved=mdemat.utils.io.readRecord(file);
            test.verifyEqual(saved.Execution.MaxPlotPoints,32000);
            app.Controls.PlotBudget.Value=12000;app.loadConfiguration(file);
            test.verifyEqual(app.Controls.PlotBudget.Value,32000);
            saved.Execution=rmfield(saved.Execution,'MaxPlotPoints');
            old=fullfile(temporary.Folder,'legacy.json');mdemat.utils.io.writeRecord(old,saved);
            app.loadConfiguration(old);test.verifyEqual(app.Controls.PlotBudget.Value,12000);
            test.verifyEqual(app.Controls.WorkerThreads.Value,2);
            app.Controls.PlotBudget.Value=32000;
            session=app.newSession(launch=false);test.addTeardown(@()rmdir(session.Directory,'s'));
            prepared=mdemat.utils.io.readRecord(session.Configuration);
            test.verifyFalse(session.Launched);test.verifyEqual(prepared.Parameters,app.parameters());
            test.verifyEqual(prepared.Execution.WorkerThreads,2);
            test.verifyEqual(prepared.Execution.MaxPlotPoints,32000);
        end

        function oneUIClockDrivesReusableWorkerAndAcceptedClose(test)
            workerPhaseTrace("case.begin");
            before=timerfindall;caller=figure('Visible','off','Name','GUI worker caller');
            test.addTeardown(@()release(caller));
            workerPhaseTrace("window.create.begin");
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            workerPhaseTrace("window.create.end");
            owned=setdiff(timerfindall,before);window=app.Figure;
            workerPhaseTrace("reference.parameters.begin");app.selectExample("heatExample");
            app.setParameters(struct('resolution',16,'finalTime',.004,'dt',.001));
            workerPhaseTrace("reference.parameters.end");workerPhaseTrace("reference.run.begin");
            run=app.runSelected(queued=false);test.addTeardown(@()release(run));
            workerPhaseTrace("reference.run.return");
            test.assertEqual(run.State,"COMPLETED",failureText(run));workerPhaseTrace("reference.completed");
            workerPhaseTrace("reference.solution.begin");reference=run.Result.Solution;pids=zeros(1,2);
            workerPhaseTrace("reference.solution.end");
            for iteration=1:2
                workerPhaseTrace("worker.queue.begin",iteration);run=app.runSelected();
                workerPhaseTrace("worker.queue.end",iteration);
                test.verifyEqual(setdiff(timerfindall,before),owned, ...
                    'A reusable numerical job must not install a second polling timer.');
                workerPhaseTrace("worker.await.begin",iteration);awaitRun(run,180);
                workerPhaseTrace("worker.await.end",iteration);test.assertEqual(run.State,"COMPLETED",failureText(run));
                workerPhaseTrace("worker.solution.compare.begin",iteration);
                test.verifyEqual(rmfield(run.Result.Solution,'Grid'),rmfield(reference,'Grid'));
                workerPhaseTrace("worker.solution.compare.end",iteration);workerPhaseTrace("worker.grid.compare.begin",iteration);
                test.verifyEqual(mdemat.data.mesh.describeRepresentation(run.Result.Solution.Grid), ...
                    mdemat.data.mesh.describeRepresentation(reference.Grid));
                workerPhaseTrace("worker.grid.compare.end",iteration);
                test.verifyTrue(run.WorkerInfo.Persistent);test.verifyTrue(run.WorkerInfo.ResultConsumed);
                test.verifyFalse(run.WorkerInfo.HasFigures);pids(iteration)=run.WorkerInfo.PID;
                workerPhaseTrace("worker.completed",iteration);
            end
            test.verifyTrue(all(isfinite(pids)&pids>0));test.verifyEqual(pids(1),pids(2));
            workerPhaseTrace("worker.reuse.verified");directory=run.WorkerInfo.SessionDirectory;
            figures=findall(groot,'Type','figure');
            workerPhaseTrace("long.parameters.begin");app.setParameters(struct('plot',true,'resolution',16,'finalTime',100,'dt',.001));
            workerPhaseTrace("long.parameters.end");workerPhaseTrace("long.queue.begin");
            run=app.runSelected();clock=tic;workerPhaseTrace("long.queue.end");workerPhaseTrace("long.frame.await.begin");
            while ismember(run.State,["QUEUED","RUNNING"])&&run.FrameSequence==0&&toc(clock)<180
                pause(.05);
            end
            test.assertGreaterThan(run.FrameSequence,0,failureText(run)+newline+run.FrameError);
            workerPhaseTrace("long.first.frame");
            test.verifyEqual(run.WorkerInfo.PID,pids(1));test.verifyNotEmpty(fieldnames(run.LatestFrame));
            test.verifyEqual(findall(groot,'Type','figure'),figures, ...
                'A hidden window must not construct live graphics or enable worker figures.');
            test.verifyEqual(app.InterfaceStatistics.LivePlotUpdates,0);
            workerPhaseTrace("close.begin");app.close();workerPhaseTrace("close.return");
            workerPhaseTrace("partial.await.begin");awaitRun(run,180);workerPhaseTrace("partial.await.end");
            workerPhaseTrace("partial.assertions.begin");test.assertEqual(run.State,"PARTIAL",failureText(run));
            test.verifyGreaterThan(run.PartialResult.Solution.Time,0);
            test.verifyLessThan(run.PartialResult.Solution.Time,100);
            test.verifyEqual(run.PartialResult.Solution.Time,run.ObservationReport.Time);
            test.verifyEmpty(fieldnames(run.Error));
            test.verifyFalse(isvalid(app));test.verifyFalse(isgraphics(window));
            test.verifyTrue(isgraphics(caller));workerPhaseTrace("partial.assertions.end");
            % The terminal Changed callback runs inside the service timer.
            % Its StopFcn and registry removal finish after that dispatch
            % unwinds; observe the exact baseline without filtering handles.
            workerPhaseTrace("resources.release.begin");test.verifyEmpty(awaitTimerRelease(before,5));
            clock=tic;while isfolder(directory)&&toc(clock)<45,pause(.1);end
            test.verifyFalse(isfolder(directory),'Closing the GUI must release its cooperative MATLAB session.');
            workerPhaseTrace("resources.release.end");workerPhaseTrace("case.end");
        end
        function closingTheWindowInvalidatesAnExternallyRetainedEditor(test)
            figures=findall(groot,'Type','figure');timers=timerfindall;
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            editor=app.Controls.Editor;panel=editor.Panel;input=editor.controls("resolution").Input;
            app.close();
            test.verifyFalse(isvalid(editor),'The window owns the lifetime of its UI-only editor.');
            test.verifyFalse(isgraphics(panel));test.verifyFalse(isgraphics(input));
            test.verifyEmpty(awaitTimerRelease(timers,5));
            test.verifyEmpty(setdiff(findall(groot,'Type','figure'),figures));
        end
        function manualReplayDrainsEveryRetainedFrameWhenLivePlottingWasDisabled(test)
            figures=findall(groot,'Type','figure');timers=timerfindall;
            app=mdemat.experiments(visible="on");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.setParameters(struct('resolution',8, ...
                'finalTime',.02,'dt',.005,'plot',false,'plotTimes',[0,.006,.02]));
            run=app.runSelected(queued=false);test.addTeardown(@()release(run));
            test.assertEqual(run.State,"COMPLETED",failureText(run));
            frames=run.CapturedFrames;test.assertGreaterThanOrEqual(numel(frames),2);
            accepted=mdemat.application.experiment.portableResult(run.Result);acceptedFrames=frames;
            test.verifyEqual(app.InterfaceStatistics.RequestedFramesPresented,0, ...
                'Disabled live plotting must not silently open a Figure.');
            test.verifyEqual(setdiff(findall(groot,'Type','figure'),figures),app.Figure);
            test.verifyEqual(string(app.Controls.Replay.Enable),"on");
            callback=app.Controls.Replay.ButtonPushedFcn;callback(app.Controls.Replay,[]);clock=tic;
            while app.InterfaceStatistics.RequestedFramesPresented<numel(frames)&&toc(clock)<30
                pause(.02);drawnow;
            end
            test.verifyEqual(app.InterfaceStatistics.RequestedFramesPresented,numel(frames), ...
                'Explicit playback must render each retained observation instead of replacing it with the last frame.');
            test.verifyEqual(mdemat.application.experiment.portableResult(run.Result),accepted);
            test.verifyEqual(run.CapturedFrames,acceptedFrames);
            test.verifySubstring(string(app.Controls.ViewNote.Text),"t="+string(frames{end}.Data.Time));
            test.verifyFalse(app.parameters().plot);test.verifyFalse(app.workerStatus().Running);
            test.verifyEqual(run.State,"COMPLETED");test.verifyEmpty(app.InterfaceErrors);
            app.close();test.verifyEmpty(awaitTimerRelease(timers,5));
            test.verifyEmpty(setdiff(findall(groot,'Type','figure'),figures));
            test.verifyTrue(all(isgraphics(figures)));
        end
    end
end

function release(value)
if isvalid(value),delete(value);end
end

function awaitRun(owner,seconds)
clock=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<seconds,pause(.05);end
assert(~ismember(owner.State,["QUEUED","RUNNING"]), ...
    'mdemat:test:GuiWorkerTimeout','The GUI service clock did not finish the actual numerical job.');
end

function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end

function remaining=awaitTimerRelease(baseline,seconds)
clock=tic;remaining=setdiff(timerfindall,baseline);
while ~isempty(remaining)&&toc(clock)<seconds
    pause(.02);remaining=setdiff(timerfindall,baseline);
end
end

function ids=watchThreads()
values=java.lang.Thread.getAllStackTraces().keySet().toArray();ids=zeros(1,numel(values));count=0;
for index=1:numel(values)
    if contains(string(values(index).getName()),"FileSystemWatchService")
        count=count+1;ids(count)=double(values(index).getId());
    end
end
ids=sort(ids(1:count));
end
function waitUntil(predicate,seconds)
clock=tic;
while ~predicate()&&toc(clock)<seconds,drawnow;pause(.02);end
end
function removeWatchFolder(folder)
for candidate=[folder,folder+"_renamed"]
    if isfolder(candidate),rmdir(candidate,'s');end
end
end

function workerPhaseTrace(phase,iteration)
% Tests-only crash trace: no run/result access and no event-loop yield.
if nargin<2,iteration=0;end
persistent sequence
if isempty(sequence),sequence=0;end
sequence=sequence+1;
record=struct('Sequence',sequence,'Phase',string(phase),'Iteration',iteration, ...
    'PID',feature('getpid'),'LocalTime',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'));
line=jsonencode(record);file=getenv('MDEMAT_GUI_WORKER_PHASE_LOG');
if ~isempty(file)
    stream=fopen(file,'a');
    if stream>=0
        fprintf(stream,'%s\n',line);fclose(stream);
    else
        fprintf('GUI_WORKER_PHASE_WRITE_FAILED\n');
    end
end
fprintf('GUI_WORKER_PHASE %s\n',line);
end
