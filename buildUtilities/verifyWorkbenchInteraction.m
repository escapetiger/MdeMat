function verifyWorkbenchInteraction(root)
%VERIFYWORKBENCHINTERACTION Exercise saved-source edits in an owned copy.
% Never call this mutating acceptance driver on a user working repository.
% All edits restore exact original text on success and failure.
directory=replace(string(root),'\','/');temporary=replace(string(tempdir),'\','/');
if ispc,directory=lower(directory);temporary=lower(temporary);end
assert(startsWith(directory,temporary),'mdemat:build:OwnedTemporaryCopy', ...
    'Source-edit acceptance runs only in an owned temporary checkout, never the working repository.');
output=fullfile(root,'outputs','checks');if ~isfolder(output),mkdir(output);end
sourceDriverPhase("setup.begin");setupMdeMat();sourceDriverPhase("setup.end");
sourceDriverPhase("window.create.begin");app=mdemat.experiments(visible="on");sourceDriverPhase("window.create.end");guard=onCleanup(@()cleanupApp(app));
file=fullfile(root,'toolbox','examples','elliptic','anisotropicEllipticExample.m');
sourceDriverPhase("source.read.begin");original=fileread(file);sourceDriverPhase("source.read.end");
sourceDriverPhase("definition.read.begin");definition=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");sourceDriverPhase("definition.read.end");
sourceDriverPhase("definition.resolution.read.begin");oldResolution=definition.SourceDefaults.resolution;sourceDriverPhase("definition.resolution.read.end");
defaultFile=definition.Source.DefaultFile;defaultText=fileread(defaultFile);
restore=onCleanup(@()writeSource(file,original));restoreDefaults=onCleanup(@()writeSource(defaultFile,defaultText));
sourceDriverPhase("category.select.begin");app.chooseFamily("elliptic");sourceDriverPhase("category.select.end");
drawnow;sourceDriverPhase("category.export.begin");exportapp(app.Figure,fullfile(output,'category-browser.png'));sourceDriverPhase("category.export.end");
sourceDriverPhase("example.select.begin");app.selectExample("anisotropicEllipticExample");sourceDriverPhase("example.select.end");
sourceDriverPhase("experiment.enter.begin");app.enterExperiment();sourceDriverPhase("experiment.enter.end");
sourceDriverPhase("default.decode.begin");values=jsondecode(defaultText);sourceDriverPhase("default.decode.end");
values.resolution=oldResolution+1;
sourceDriverPhase("default.first.write.begin");mdemat.application.experiment.writeOptions(defaultFile,values,overwrite=true);sourceDriverPhase("default.first.write.end");
clock=tic;
while toc(clock)<10
    sourceDriverPhase("default.poll.pause.begin");pause(.05);sourceDriverPhase("default.poll.pause.end");
    sourceDriverPhase("default.poll.validate.begin");request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());sourceDriverPhase("default.poll.validate.end");
    sourceDriverPhase("default.poll.effective.read.begin");
    if request.EffectiveParameters.resolution==oldResolution+1,sourceDriverPhase("default.poll.effective.equal");break;end
    sourceDriverPhase("default.poll.effective.unequal");
end
sourceDriverPhase("default.parameters.read.begin");p=app.parameters();sourceDriverPhase("default.parameters.read.end");
assert(~isfield(p,'resolution')&&request.EffectiveParameters.resolution==oldResolution+1);defaultFollow=true;
p.resolution=oldResolution+4;
sourceDriverPhase("explicit.parameters.set.begin");app.setParameters(p);sourceDriverPhase("explicit.parameters.set.end");
values.resolution=oldResolution+2;
sourceDriverPhase("default.second.write.begin");mdemat.application.experiment.writeOptions(defaultFile,values,overwrite=true);sourceDriverPhase("default.second.write.end");
sourceDriverPhase("default.refresh.begin");app.refreshSource(force=true);sourceDriverPhase("default.refresh.end");
sourceDriverPhase("explicit.parameters.read.begin");p=app.parameters();sourceDriverPhase("explicit.parameters.read.end");assert(p.resolution==oldResolution+4);userEditRetained=true;
changed=original;
sourceDriverPhase("syntax.break.write.begin");writeSource(file,[changed,newline,'function broken(']);sourceDriverPhase("syntax.break.write.end");
sourceDriverPhase("syntax.break.refresh.begin");app.refreshSource(force=true);sourceDriverPhase("syntax.break.refresh.end");
assert(strcmp(app.Controls.Run.Enable,'off'));syntaxBlocked=true;
sourceDriverPhase("syntax.repair.write.begin");writeSource(file,original);sourceDriverPhase("syntax.repair.write.end");
sourceDriverPhase("syntax.repair.refresh.begin");app.refreshSource(force=true);sourceDriverPhase("syntax.repair.refresh.end");
sourceDriverPhase("syntax.repair.parameters.read.begin");p=app.parameters();sourceDriverPhase("syntax.repair.parameters.read.end");assert(p.resolution==oldResolution+4);
p=struct('plot',false,'method',"h1",'resolution',3);
sourceDriverPhase("solution.parameters.set.begin");app.setParameters(p);sourceDriverPhase("solution.parameters.set.end");
sourceDriverPhase("solution.run.begin");run=app.runSelected(queued=false);sourceDriverPhase("solution.run.end");assert(run.State=="COMPLETED");assert(run.ObservationReport.SourceIdentity.Consistent);
drawnow;sourceDriverPhase("solution.export.begin");exportapp(app.Figure,fullfile(output,'experiment-result.png'));sourceDriverPhase("solution.export.end");
sourceDriverPhase("view.create.begin");view=app.plotSelectedView(visible="on");sourceDriverPhase("view.create.end");
plotGuard=onCleanup(@()cleanupView(view));
sourceDriverPhase("view.draw.begin");drawnow;sourceDriverPhase("view.draw.end");
sourceDriverPhase("view.export.begin");exportgraphics(view.Figures(1),fullfile(output,'accepted-solution.png'));sourceDriverPhase("view.export.end");
sourceDriverPhase("transport.select.begin");app.selectExample("transportStudy");sourceDriverPhase("transport.select.end");
sourceDriverPhase("transport.enter.begin");app.enterExperiment();sourceDriverPhase("transport.enter.end");
sourceDriverPhase("transport.method.set.begin");app.Controls.Editor.setValue("method","uwdg");sourceDriverPhase("transport.method.set.end");
sourceDriverPhase("transport.integrator.set.begin");app.Controls.Editor.setValue("integrator","sdirk2");sourceDriverPhase("transport.integrator.set.end");
sourceDriverPhase("transport.parameters.read.begin");p=app.parameters();sourceDriverPhase("transport.parameters.read.end");assert(p.method=="uwdg"&&p.integrator=="sdirk2");
sourceDriverPhase("transport.draw.begin");drawnow;sourceDriverPhase("transport.draw.end");
sourceDriverPhase("transport.export.begin");exportapp(app.Figure,fullfile(output,'solver-parameters.png'));sourceDriverPhase("transport.export.end");
% A queued/accepted run sees edits and stops using the existing control path.
sourceDriverMexEvidence();
sourceDriverPhase("stopcase.select.begin");app.selectExample("heatExample");sourceDriverPhase("stopcase.select.end");
sourceDriverPhase("stopcase.parameters.set.begin");app.setParameters(struct('plot',false,'finalTime',.03,'dt',.0005));sourceDriverPhase("stopcase.parameters.set.end");
sourceDriverPhase("stopcase.queue.begin");run=app.runSelected(isolated=false);sourceDriverPhase("stopcase.queue.end");run.cancel();
% This driver deliberately invokes synchronously after installing its
% observer; settle the automatic local queue before that observer exists.
flagKey='MdeMatSourceEditAcceptanceObserved';setappdata(app.Figure,flagKey,false);
listener=addlistener(run,'Changed',@(~,~)editAtAccepted(app,run,file,original,flagKey));
listenerGuard=onCleanup(@()delete(listener));
runningBefore=nnz(startsWith(run.Log,"Running: "));
sourceDriverPhase("stopcase.run.begin");run.run();sourceDriverPhase("stopcase.run.end");assert(nnz(startsWith(run.Log,"Running: "))-runningBefore==1, ...
    'mdemat:build:SingleInvocation','Source-edit acceptance must invoke exactly one deliberate numerical attempt.');
edited=getappdata(app.Figure,flagKey);
sourceDriverPhase("stopcase.assert.begin");assert(edited&&run.State=="PARTIAL");assert(~run.ObservationReport.SourceIdentity.Consistent);
assert(~isempty(run.ObservationReport.SourceIdentity.ChangedFiles));sourceDriverPhase("stopcase.assert.end");
sourceDriverPhase("final.restore.write.begin");writeSource(file,original);sourceDriverPhase("final.restore.write.end");
sourceDriverPhase("final.restore.refresh.begin");app.refreshSource(force=true);sourceDriverPhase("final.restore.refresh.end");
report=struct('Version','1.0.0','DefaultFollowed',defaultFollow,'AutomaticRefresh',true,'UserEditRetained',userEditRetained, ...
    'SyntaxBlocked',syntaxBlocked,'Recovered',true,'SolverChoices',true,'SourceEditStops',true, ...
    'StoppedTime',run.ObservationReport.Time,'SourceIdentity',run.ObservationReport.SourceIdentity);
writeBuildEvidence(fullfile(output,'live-acceptance.json'),report);
% No nested function handle retains this workspace. Detach the observer
% before disposing its owned graphics, then restore the original source.
clear listenerGuard
clear plotGuard
clear guard
clear restoreDefaults restore
sourceDriverPhase("driver.complete");
end
function editAtAccepted(app,run,file,original,flagKey)
 if ~getappdata(app.Figure,flagKey)&&run.State=="RUNNING"&&isfield(run.Progress,'AcceptedStep')&&run.Progress.AcceptedStep>0
  setappdata(app.Figure,flagKey,true);
  sourceDriverPhase("accepted.callback.write.begin");writeSource(file,[original,newline,'% accepted-boundary source edit']);sourceDriverPhase("accepted.callback.write.end");
  sourceDriverPhase("accepted.callback.refresh.begin");app.refreshSource(force=true);sourceDriverPhase("accepted.callback.refresh.end");
 end
end
function writeSource(file,text)
f=fopen(file,'w','n','UTF-8');assert(f>=0);c=onCleanup(@()fclose(f));fwrite(f,unicode2native(text,'UTF-8'),'uint8');
end
function cleanupApp(app)
sourceDriverPhase("cleanup.app.begin");if isvalid(app),delete(app);end;sourceDriverPhase("cleanup.app.end");
end
function cleanupView(view)
sourceDriverPhase("cleanup.view.begin");
if ~isempty(view.Session)&&isvalid(view.Session),view.Session.finalize();end
sourceDriverPhase("cleanup.view.session.end");delete(view.Figures(isgraphics(view.Figures)));sourceDriverPhase("cleanup.view.end");
end

function sourceDriverPhase(phase)
% Optional diagnostic only; never reads a run/result or yields UI events.
file=getenv('MDEMAT_GUI_WORKER_PHASE_LOG');if isempty(file),return;end
persistent sequence
if isempty(sequence),sequence=0;end
sequence=sequence+1;
record=struct('Case',"verifyWorkbenchInteraction",'Sequence',sequence,'Phase',string(phase), ...
    'PID',feature('getpid'),'LocalTime',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'));
line=jsonencode(record);stream=fopen(file,'a');
if stream>=0,fprintf(stream,'%s\n',line);fclose(stream);else,fprintf('SOURCE_DRIVER_PHASE_WRITE_FAILED\n');end
fprintf('SOURCE_DRIVER_PHASE %s\n',line);
end

function sourceDriverMexEvidence()
% One-time diagnostic of files actually loaded in this fresh driver process.
file=getenv('MDEMAT_GUI_WORKER_PHASE_LOG');if isempty(file),return;end
[~,mexFiles]=inmem('-completenames');
writeBuildEvidence(fullfile(fileparts(file),'source-driver-loaded-mex.json'), ...
    struct('PID',feature('getpid'),'Phase',"BeforeStopCase",'LoadedMEXFiles',string(mexFiles), ...
    'Scope',"Actual loaded file inventory only; no project kernel or speed claim."));
end
