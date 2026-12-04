function report=verifyGuiLiveWorkload(options)
%VERIFYGUILIVEWORKLOAD Accept actual visible two-dimensional GUI experiments.
% This verifier runs the production example, controller, reusable MATLAB
% worker, sampler and host graphics. It introduces no source edits or PDE
% implementation. Concurrent functional validation is permitted; the raw
% wall samples are observations, never an uncontended performance claim.
arguments
    options.OutputDirectory (1,1) string = ""
    options.Resolution (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.Resolution,3)} = 8
    options.Timeout (1,1) double {mustBePositive,mustBeFinite} = 240
    options.CleanupTimeout (1,1) double {mustBePositive,mustBeFinite} = 60
end
root=string(fileparts(fileparts(mfilename('fullpath'))));
priorPath=path;priorRng=rng;priorThreads=maxNumCompThreads();previous=get(groot,'CurrentFigure');
environment=onCleanup(@()restoreHostEnvironment(priorPath,priorRng,priorThreads,previous));
addpath(root);setupMdeMat();
[~,reviewed]=mdemat.application.experiment.refreshExampleCatalog(force=true);
source=reviewed.Snapshot.Production;
directory=options.OutputDirectory;
if strlength(directory)==0
    directory=fullfile(root,'outputs','checks','gui-live-workload',string(java.util.UUID.randomUUID().toString()));
end
assert(~isfolder(directory),'mdemat:build:ExistingLiveEvidence','Use a new evidence directory.');
mkdir(directory);directory=string(java.io.File(char(directory)).getCanonicalPath());
caller=figure('Visible','off','Name','Live-workload caller sentinel');
callerGuard=onCleanup(@()deleteOwnedFigure(caller));
report=struct('Schema','MdeMat.guiLiveWorkload','Version','1.0.0','Status','RUNNING', ...
    'ProductionSourceStamp',source.Stamp,'ExperimentSourceStamp',reviewed.Stamp, ...
    'MetadataSHA256',reviewed.Snapshot.MetadataSHA256,'SourceFiles',source.Files,'EvidenceDirectory',directory, ...
    'Release',version('-release'),'Computer',computer,'ParentPID',feature('getpid'), ...
    'Scope','Visible production GUI and real two-dimensional numerical workers with an explicitly selected 25% physical-sampling budget. Raw wall samples may overlap other functional validation and are not a serial performance comparison or a hard duty-cycle guarantee.');
try
    cases=struct([]);
    for meshType=["structured","unstructured"]
        value=verifyCase(meshType,directory,options,reviewed.Stamp,caller);
        if isempty(cases),cases=value;else,cases(end+1)=value;end %#ok<AGROW>
        report.Cases=cases;writeBuildEvidence(fullfile(directory,'report.json'),report);
    end
    [~,after]=mdemat.application.experiment.refreshExampleCatalog(force=true);
    assert(after.Stamp==reviewed.Stamp&&after.Snapshot.Production.Stamp==source.Stamp&& ...
        after.Snapshot.MetadataSHA256==reviewed.Snapshot.MetadataSHA256&& ...
        isequal(sourceFiles(source.Files),sourceFiles(after.Snapshot.Production.Files)),'mdemat:build:LiveSourceChanged','Production source changed during the acceptance run.');
    assert(isequal(rng,priorRng)&&maxNumCompThreads()==priorThreads, ...
        'mdemat:build:LiveHostEnvironment','GUI execution changed host RNG or computation threads.');
    report.Status='PASS';report.SourceUnchanged=true;report.HostRngPreserved=true;report.HostThreadsPreserved=true;
    writeBuildEvidence(fullfile(directory,'report.json'),report);
catch failure
    report.Status='FAILED';report.Error=errorRecord(failure);
    writeBuildEvidence(fullfile(directory,'report.json'),report);clear environment;rethrow(failure);
end
clear callerGuard environment
end

function record=verifyCase(meshType,directory,options,sourceStamp,caller)
beforeTimers=timerfindall;beforeFigures=findall(groot,'Type','figure');
beforeRng=rng;beforeThreads=maxNumCompThreads();
app=[];owner=[];sessionDirectory="";workerPID=NaN;
frames={};hostSamples={};events=struct('Seconds',{},'State',{},'FrameSequence',{},'LivePlotUpdates',{});
assets={};lastHostUpdates=0;lastSequence=0;start=tic;changedDisplay=false;raw=struct();
rawFile=fullfile(directory,meshType+'-raw.mat');caseFile=fullfile(directory,meshType+'-report.json');
record=struct('MeshType',meshType,'Status','RUNNING');
try
    app=mdemat.experiments(visible="on");
    appGuard=onCleanup(@()releaseApp(app,options.CleanupTimeout));
    ownedTimers=setdiff(timerfindall,beforeTimers);
    assert(isscalar(ownedTimers)&&string(ownedTimers.Name)=="MdeMat workbench service", ...
        'mdemat:build:LiveServiceTimer','The visible GUI must own exactly one service timer.');
    app.selectExample("affineDiffusionExample");app.enterExperiment();
    parameters=struct('method',"h1",'meshType',meshType,'meshSeed',11, ...
        'resolution',options.Resolution,'degree',1,'finalTime',100,'dt',.001, ...
        'plot',true,'outputDirectory',"");
    app.setParameters(parameters);app.Controls.WorkerThreads.Value=1;
    app.Controls.VisualBudget.Value=25;
    beforeRun=findall(groot,'Type','figure');owner=app.runSelected();
    subscription=addlistener(owner,'Changed',@observeFrame);
    listenerGuard=onCleanup(@()releaseListener(subscription));
    while ismember(owner.State,["QUEUED","RUNNING"])&&toc(start)<options.Timeout
        pause(.025);observeFrame();observeHost();
        if app.InterfaceStatistics.LivePlotUpdates>=2&&numel(hostSamples)>=2&&numel(frames)>=2&&changedDisplay,break;end
    end
    assert(owner.State=="RUNNING"&&app.InterfaceStatistics.LivePlotUpdates>=2&& ...
        numel(hostSamples)>=2&&numel(frames)>=2&&changedDisplay, ...
        'mdemat:build:Live2DUpdates','Two actual host-rendered intermediate frames were not observed. %s %s',failureText(owner),owner.FrameError);
    assert(isempty(app.InterfaceErrors)&&app.InterfaceStatistics.LivePlotErrors==0, ...
        'mdemat:build:LiveHostErrors','The actual host renderer reported an error.');
    workerPID=owner.WorkerInfo.PID;sessionDirectory=string(owner.WorkerInfo.SessionDirectory);
    exportgraphics(assets{1},fullfile(directory,meshType+'-live.png'));
    stopClock=tic;callbackClock=tic;cancel=app.Controls.Cancel.ButtonPushedFcn;cancel([],[]);
    callbackSeconds=toc(callbackClock);
    assert(owner.CancelRequested,'mdemat:build:LiveStopDelivery','The GUI stop callback was not delivered.');
    while ismember(owner.State,["QUEUED","RUNNING"])&&toc(stopClock)<options.Timeout
        pause(.025);observeFrame();observeHost();
    end
    stopSeconds=toc(stopClock);
    assert(owner.State=="PARTIAL"&&isempty(fieldnames(owner.Error))&&isempty(owner.ObservationErrors), ...
        'mdemat:build:LivePartial','The real GUI stop did not retain an error-free accepted partial result. State=%s; %s; observer=%s', ...
        owner.State,failureText(owner),join(owner.ObservationErrors,newline));
    partial=owner.PartialResult;time=owner.ObservationReport.Time;
    assert(time>0&&time<parameters.finalTime&&owner.LatestFrame.Data.Time==time, ...
        'mdemat:build:LivePartialTime','The final numeric frame must retain the actual partial time.');
    presentation=mdemat.application.experiment.resultPresentation(partial);
    view=presentation.Views(find([presentation.Views.Kind]=="fem"&[presentation.Views.Field]=="U",1));
    assert(~isempty(view),'mdemat:build:LiveAcceptedField','The actual accepted finite-element coefficients are unavailable.');
    accepted=mdemat.application.experiment.resultViewData(partial,view,maxPoints=12000);
    assert(accepted.Time==time,'mdemat:build:LiveAcceptedTime','The sampled partial field has a different accepted time.');
    X=accepted.Samples.Coordinates;exact=1+X(1,:)+X(2,:)+time;
    manufacturedError=max(abs(accepted.Samples.Values-exact));
    assert(manufacturedError<=2e-10,'mdemat:build:LiveManufacturedField', ...
        'The accepted manufactured field exceeds the original 2e-10 scale: %.17g.',manufacturedError);
    visual=owner.ObservationReport.Visualization;interface=app.InterfaceStatistics;
    pacing=visual.Pacing;
    if pacing.WarmSamples==0
        expectedQuiet=visual.MinimumIntervalSeconds;
        assert(pacing.SmoothedSeconds==0,'mdemat:build:LiveColdPacing','Cold setup contaminated the warm cost estimate.');
    else
        expectedQuiet=max([0,visual.MinimumIntervalSeconds-visual.LastSamplingSeconds, ...
            pacing.SmoothedSeconds*(1/visual.TargetSamplingFraction-1)]);
        assert(pacing.SmoothedSeconds>0,'mdemat:build:LiveWarmPacing','A real warm capture has no measured cost.');
    end
    assert(~owner.WorkerInfo.HasFigures&&visual.GeometryWrites==1&&visual.ValueWrites>=2&& ...
        visual.FinalFrameCaptured&&visual.SamplingAttempts==visual.ValueWrites+visual.SamplingFailures&& ...
        visual.TargetSamplingFraction==.25&&pacing.Updates==visual.SamplingAttempts&& ...
        pacing.WarmSamples==visual.SamplingAttempts-1&&pacing.ColdSeconds>0&& ...
        pacing.ColdSeconds<=visual.SamplingSeconds&&visual.QuietDelaySeconds==expectedQuiet, ...
        'mdemat:build:LiveCaptureProtocol','Worker geometry, capture pacing or accepted-final-frame accounting differs.');
    identity=owner.ObservationReport.SourceIdentity;
    assert(identity.Consistent&&identity.StartStamp==sourceStamp&&identity.EndStamp==sourceStamp, ...
        'mdemat:build:LiveWorkerSource','The worker used different or changed production source.');
    assert(isequal(rng,beforeRng)&&maxNumCompThreads()==beforeThreads, ...
        'mdemat:build:LiveCaseEnvironment','The GUI changed caller RNG or threads.');
    assert(isequal(setdiff(timerfindall,beforeTimers),ownedTimers)&&isgraphics(caller), ...
        'mdemat:build:LiveOwnership','The GUI added a second service timer or deleted a caller Figure.');
    raw=struct('Version','1.0.0','Input',parameters,'Frames',{frames},'HostSamples',{hostSamples}, ...
        'Events',events,'AcceptedPortable',mdemat.application.experiment.portableResult(partial), ...
        'AcceptedDisplay',accepted,'ObservationReport',owner.ObservationReport, ...
        'WorkerInfo',owner.WorkerInfo,'InterfaceStatistics',interface,'StopCallbackSeconds',callbackSeconds, ...
        'StopToTerminalSeconds',stopSeconds, ...
        'HostRngBefore',beforeRng,'HostRngAfter',rng,'HostThreadsBefore',beforeThreads, ...
        'HostThreadsAfter',maxNumCompThreads(),'SourceStamp',sourceStamp);
    save(rawFile,'raw','-v7.3');
    record=struct('MeshType',meshType,'Status','PASS','Input',parameters,'WorkerPID',workerPID, ...
        'WorkerFramesObserved',numel(frames),'HostFramesObserved',numel(hostSamples), ...
        'HostInterface',interface,'WorkerVisualization',visual,'PartialTime',time, ...
        'ManufacturedMaximumError',manufacturedError,'ManufacturedTolerance',2e-10, ...
        'SourceIdentity',identity,'StopCallbackSeconds',callbackSeconds,'StopToTerminalSeconds',stopSeconds,'RawMAT',rawFile, ...
        'OneFigurePerView',true,'Actual2DArtistsRetained',true,'FullPhysicalMesh',true, ...
        'HostRngPreserved',true,'HostThreadsPreserved',true);
    delete(subscription);clear listenerGuard;app.close();
    waitForCleanup();
    record.ExactTimerBaselineRestored=true;record.ExactFigureBaselineRestored=true;
    record.WorkerExited=true;record.SessionDirectoryRemoved=true;
    writeBuildEvidence(caseFile,record);clear listenerGuard appGuard
catch failure
    record.Status='FAILED';record.Error=errorRecord(failure);
    raw.Version='1.0.0';raw.Frames=frames;raw.HostSamples=hostSamples;raw.Events=events;raw.Failure=record.Error;
    if ~isempty(owner)&&isvalid(owner)
        raw.RunState=owner.State;raw.RunError=owner.Error;raw.ObservationErrors=owner.ObservationErrors;
        raw.FrameError=owner.FrameError;raw.ObservationReport=owner.ObservationReport;
        if ~isempty(app)&&isvalid(app),raw.InterfaceErrors=app.InterfaceErrors;end
        raw.Progress=owner.Progress;raw.WorkerInfo=owner.WorkerInfo;raw.LatestFrame=owner.LatestFrame;
        record.RunState=owner.State;record.RunError=owner.Error;record.ObservationErrors=owner.ObservationErrors;
        if ~isempty(owner.PartialResult)
            raw.AcceptedPortable=mdemat.application.experiment.portableResult(owner.PartialResult);
        end
    end
    save(rawFile,'raw','-v7.3');
    clear listenerGuard appGuard
    writeBuildEvidence(caseFile,record);rethrow(failure);
end

    function observeFrame(varargin)
        if isempty(owner)||~isvalid(owner),return;end
        if owner.FrameSequence>lastSequence
            packet=owner.LatestFrame;
            assert(mdemat.utils.base.isPlainValue(packet),'mdemat:build:LivePlainFrame','A live frame contains a mathematical or graphics owner.');
            frames{end+1}=packet;lastSequence=owner.FrameSequence;
        end
    end
    function observeHost()
        if ~isvalid(app)||app.InterfaceStatistics.LivePlotUpdates<=lastHostUpdates,return;end
        created=setdiff(findall(groot,'Type','figure'),beforeRun);
        assert(isscalar(created),'mdemat:build:LiveSingleFigure','One live physical view must own one independent Figure.');
        ax=findall(created,'Type','axes');field=findall(ax,'Type','patch');
        if isempty(field),field=findall(ax,'Type','surface');end
        mesh=findall(ax,'Tag','MdeMatMesh');bar=findall(created,'Type','colorbar');
        assert(isscalar(ax)&&isscalar(field)&&isscalar(mesh)&&isscalar(bar), ...
            'mdemat:build:Live2DArtists','The actual 2D scalar field, mesh and colorbar must each have one artist.');
        current={created,ax,field,mesh,bar};
        if isempty(assets),assets=current;else,assert(isequal(current,assets), ...
                'mdemat:build:LiveArtistReplaced','An actual value update replaced its Figure/axes/field/mesh/colorbar.');end
        if isgraphics(field,'patch'),values=field.FaceVertexCData;else,values=field.CData;end
        matched=[];
        for index=numel(frames):-1:1
            if isequaln(values(:),frames{index}.Data.Samples.Values(:)),matched=index;break;end
        end
        assert(~isempty(matched),'mdemat:build:LiveDisplayedValues','The displayed CData does not match any observed actual worker frame.');
        bounds=[min(mesh.XData,[],'omitnan'),max(mesh.XData,[],'omitnan'), ...
            min(mesh.YData,[],'omitnan'),max(mesh.YData,[],'omitnan')];
        assert(isequal(bounds,[0,1,0,1]),'mdemat:build:LivePhysicalMesh','The actual mesh does not cover the complete unit-square domain.');
        if ~isempty(hostSamples)&&~isequaln(values,hostSamples{1}.DisplayedValues),changedDisplay=true;end
        lastHostUpdates=app.InterfaceStatistics.LivePlotUpdates;
        hostSamples{end+1}=struct('Seconds',toc(start),'InterfaceUpdates',lastHostUpdates, ...
            'MatchedFrameSequence',frames{matched}.Sequence,'MatchedFrameTime',frames{matched}.Data.Time, ...
            'DisplayedValues',values,'MeshX',mesh.XData,'MeshY',mesh.YData, ...
            'GraphicsObjects',numel(findall(created)),'HostStatistics',app.InterfaceStatistics);
        events(end+1)=struct('Seconds',toc(start),'State',owner.State, ...
            'FrameSequence',owner.FrameSequence,'LivePlotUpdates',lastHostUpdates);
    end
    function waitForCleanup()
        clock=tic;
        while toc(clock)<options.CleanupTimeout
            currentTimers=timerfindall;currentFigures=findall(groot,'Type','figure');
            timersReleased=isempty(setdiff(currentTimers,beforeTimers))&&isempty(setdiff(beforeTimers,currentTimers));
            figuresReleased=isempty(setdiff(currentFigures,beforeFigures))&&isempty(setdiff(beforeFigures,currentFigures));
            if timersReleased&&figuresReleased&&~isfolder(sessionDirectory)&&~pidAlive(workerPID),return;end
            pause(.05);
        end
        assert(false,'mdemat:build:LiveResourceLeak','The owned worker/IPC/GUI timer or Figure was not reclaimed.');
    end

end

function value=pidAlive(pid)
if ~isfinite(pid),value=false;return;end
try
    handle=javaMethod('of','java.lang.ProcessHandle',int64(pid));
    value=handle.isPresent()&&handle.get().isAlive();return;
catch
    % Older JVMs need the same exact owned PID query through the native OS.
end
if ispc
    executable=fullfile(getenv('SystemRoot'),'System32','tasklist.exe');
    [status,text]=system(sprintf('"%s" /FI "PID eq %.0f" /FO CSV /NH',executable,pid));
    assert(status==0,'mdemat:build:LivePIDQuery','The owned worker PID could not be inspected.');
    value=~isempty(regexp(text,sprintf('"[^\"]+","%.0f",',pid),'once'));
else
    [status,~]=system(sprintf('kill -0 %.0f 2>/dev/null',pid));value=status==0;
end
end
function value=errorRecord(failure)
value=struct('Identifier',failure.identifier,'Message',failure.message, ...
    'Report',getReport(failure,'extended','hyperlinks','off'));
end
function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end
function deleteOwnedFigure(figure)
if isgraphics(figure),delete(figure);end
end

function restoreHostEnvironment(priorPath,priorRng,priorThreads,previous)
path(priorPath);rng(priorRng);maxNumCompThreads(priorThreads);
if isempty(previous)||isgraphics(previous),set(groot,'CurrentFigure',previous);end
end

function releaseListener(subscription)
if ~isempty(subscription)&&isvalid(subscription),delete(subscription);end
end
function releaseApp(app,limit)
if isempty(app)||~isvalid(app),return;end
app.close();clock=tic;
while isvalid(app)&&toc(clock)<limit,pause(.05);end
if isvalid(app),delete(app);end
end

function values=sourceFiles(records)
values=reshape(string({records.Path}),[],1)+"|"+reshape(string({records.SHA256}),[],1);
end
