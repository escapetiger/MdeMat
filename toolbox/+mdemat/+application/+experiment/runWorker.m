function runWorker(directory,options)
%RUNWORKER Execute one trusted request in its independent MATLAB process.
% Internal IPC entrypoint. Progress is small and paced; the accepted result
% is serialized once at termination through explicit mathematical codecs.
% The desktop sends cooperative stop signals, never interrupts an LU/MEX
% kernel and never receives live objects or cross-process graphics handles.
arguments
    directory (1,1) string
    options.reuseSession (1,1) logical = false
    options.sessionDirectory (1,1) string = ""
    options.liveVisualization (1,1) logical = false
    options.maxPlotPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPlotPoints,16)} = 12000
    options.visualizationInterval (1,1) double {mustBePositive,mustBeFinite} = .5
    options.visualizationFraction (1,1) double {mustBePositive,mustBeFinite,mustBeLessThanOrEqual(options.visualizationFraction,1)} = .25
    options.visualizationMode (1,1) string {mustBeMember(options.visualizationMode,["realtime","timeNodes"])}
    options.visualizationTimes double
end
clock=tic;owner=[];listener=[];frameListener=[];sequence=0;lastNotice=[];lastParent=[];
parentPID=NaN;parentInspection=true;pid=feature('getpid');stopSeen=false;sourceSignalSeen=false;workerStopReason="";
initialFigures=findall(groot,'Type','figure');
previousDirectory=pwd;previousPath=path;previousThreads=maxNumCompThreads();previousRng=rng;
environmentGuard=onCleanup(@()restoreWorkerEnvironment(previousDirectory,previousPath, ...
    previousThreads,previousRng,initialFigures,options.reuseSession));
frameClock=[];frameSequence=0;geometryId="";frameError="";
quietDelay=options.visualizationInterval;samplingSeconds=0;samplingAttempts=0;
pacing=struct();captureState=frameCapturePolicy("realtime",[]);interpolationPolicy="";
samplingFailures=0;lastSamplingSeconds=0;finalSamplingAttempted=false;finalFrameCaptured=false;
frameErrors=strings(0,1);frameSeconds=0;geometryWrites=0;valueWrites=0;lastGeometry=struct();
selectedViewId="";selectionSequence=0;capturedSelection=-1;lastViewWrite=[];lastViewProbe=[];

progress=struct('Phase','WorkerPreparation','Status','RUNNING','AcceptedStep',0, ...
    'Time',[],'CompletedCases',0,'RequestedCases',0,'ElapsedSeconds',0);
try
    data=load(fullfile(directory,'request.mat'),'message');request=data.message;
    assert(isstruct(request)&&isscalar(request)&&mdemat.utils.base.isPlainValue(request)&& ...
        all(isfield(request,{'Schema','Version','Id','Parameters','SourceStamp','ParentPID','Root','WorkerThreads','WorkingDirectory'}))&& ...
        string(request.Schema)=="MdeMat.workerRequest"&&string(request.Version)=="1.0.0", ...
        'mdemat:experiment:WorkerRequest','Invalid owned worker request.');
    % Standalone and persistent jobs use the same explicit display settings.
    % No worker Figure is needed to produce a physical accepted-state frame.
    if isfield(request,'LiveVisualization')
        validateattributes(request.LiveVisualization,{'logical'},{'scalar'});
        options.liveVisualization=request.LiveVisualization;
    end
    if isfield(request,'MaxPlotPoints')
        validateattributes(request.MaxPlotPoints,{'double'},{'scalar','integer','finite','>=',16});
        options.maxPlotPoints=request.MaxPlotPoints;
    end
    if isfield(request,'VisualizationInterval')
        validateattributes(request.VisualizationInterval,{'double'},{'scalar','positive','finite'});
        options.visualizationInterval=request.VisualizationInterval;quietDelay=options.visualizationInterval;
    end
    if isfield(request,'VisualizationFraction')
        validateattributes(request.VisualizationFraction,{'double'},{'scalar','real','positive','finite','<=',1});
        options.visualizationFraction=request.VisualizationFraction;
    end
    if isfield(request,'VisualizationMode'),options.visualizationMode=string(request.VisualizationMode);end
    if isfield(request,'VisualizationTimes'),options.visualizationTimes=request.VisualizationTimes;end
    expected=normalizePath(request.Root);actual=normalizePath(mdemat.utils.environment.toolboxRoot());
    assert(expected==actual,'mdemat:experiment:WorkerShadowed','The worker resolved a different toolbox root.');
    parentPID=request.ParentPID;
    parentAlive();
    assert((isstring(request.WorkingDirectory)&&isscalar(request.WorkingDirectory)||ischar(request.WorkingDirectory)&&isrow(request.WorkingDirectory))&& ...
        isfolder(request.WorkingDirectory),'mdemat:experiment:WorkerWorkingDirectory','The caller working directory no longer exists.');
    cd(request.WorkingDirectory);
    validateattributes(request.WorkerThreads,{'double'},{'scalar','real','finite','positive','integer'});
    maxNumCompThreads(request.WorkerThreads);
    writeProgress(true);
    validated=mdemat.application.experiment.validateRequest(request.Id,request.Parameters);
    if isfield(request,'Configuration'),verifyOptionsBinding(validated.Configuration,request.Configuration);end
    [captureState,options]=resolveFrameCapturePolicy(validated.EffectiveParameters,options);
    % Public nodes retain data even when the desktop does not paint live.
    if options.visualizationMode=="timeNodes",options.liveVisualization=true;end
    owner=mdemat.application.experiment.ExperimentRun(validated,sourceStamp=string(request.SourceStamp),suppressNativePlot=true);
    if options.reuseSession,owner.inheritWorkerSource();end
    listener=addlistener(owner,'Changed',@observe);
    if options.liveVisualization,frameListener=addlistener(owner,'AcceptedBoundary',@observeFrame);end
    owner.run(throwOnFailure=false,maxPlotPoints=options.maxPlotPoints, ...
        visualizationMode=options.visualizationMode,visualizationTimes=options.visualizationTimes, ...
        notifyAcceptedFrames=options.liveVisualization);
    if options.reuseSession,owner.commitWorkerSource();end
    delete(listener);listener=[];
    if ~isempty(frameListener),delete(frameListener);frameListener=[];end
    accepted=[];partial=[];serialization=tic;
    if ~isempty(owner.Result),accepted=mdemat.application.experiment.portableResult(attachFrames(owner.Result));end
    if ~isempty(owner.PartialResult),partial=mdemat.application.experiment.portableResult(attachFrames(owner.PartialResult));end
    figures=ownFigures();
    if options.reuseSession
        for finishedFigure=reshape(figures,1,[])
            if isgraphics(finishedFigure),delete(finishedFigure);end
        end
        figures=gobjects(0,1);
    end
    observation=owner.ObservationReport;
    observation.Visualization=struct('Enabled',options.liveVisualization,'Updates',valueWrites, ...
        'GeometryWrites',geometryWrites,'ValueWrites',valueWrites,'Seconds',frameSeconds, ...
        'MaximumPoints',options.maxPlotPoints,'MinimumIntervalSeconds',options.visualizationInterval, ...
        'TargetSamplingFraction',options.visualizationFraction,'Pacing',pacing, ...
        'Mode',options.visualizationMode,'NodeCapture',frameCaptureReport(captureState), ...
        'SamplingSeconds',samplingSeconds,'SamplingAttempts',samplingAttempts, ...
        'SamplingFailures',samplingFailures,'LastSamplingSeconds',lastSamplingSeconds, ...
        'QuietDelaySeconds',quietDelay,'FinalFrameCaptured',finalFrameCaptured, ...
        'Scope','Accepted-state physical sampling, reference capture, geometry identity and binary publication. The first cold capture is separate from warm exponential-mean pacing. The requested interval and sampling work fraction are long-run targets, not hard bounds for cold setup, spikes or final frames. Realtime publication keeps the newest accepted frame; explicit time-node packets are retained separately within declared limits. Numerical time and accepted states are unchanged. Static primary geometry is transmitted only when its identity changes. No native worker Figures.');
    message=struct('Schema','MdeMat.workerTerminal','Version','1.0.0', ...
        'State',owner.State,'Result',accepted,'PartialResult',partial, ...
        'ObservationReport',observation,'Error',owner.Error, ...
        'Progress',previewValue(owner.Progress),'Log',owner.Log, ...
        'ObservationErrors',[owner.ObservationErrors;frameErrors],'ElapsedSeconds',owner.ElapsedSeconds, ...
        'HasFigures',~isempty(figures),'PID',pid,'SerializationSeconds',toc(serialization), ...
        'WorkerBodySeconds',toc(clock),'ComputationThreads',maxNumCompThreads(),'WorkingDirectory',string(pwd), ...
        'ParentPIDInspectionAvailable',parentInspection,'WorkerStopReason',workerStopReason, ...
        'FrameError',frameError,'Persistent',options.reuseSession, ...
        'FrameCaptureReport',frameCaptureReport(captureState));
catch failure
    if ~isempty(listener)&&isvalid(listener),delete(listener);end
    if ~isempty(frameListener)&&isvalid(frameListener),delete(frameListener);end
    figures=ownFigures();
    message=struct('Schema','MdeMat.workerTerminal','Version','1.0.0','State',"FAILED", ...
        'Result',[],'PartialResult',[],'ObservationReport',struct('Status','FAILED', ...
        'Reason',failure.identifier,'ElapsedSeconds',toc(clock)), ...
        'Error',struct('Identifier',failure.identifier,'Message',failure.message, ...
        'Stack',failure.stack,'Report',getReport(failure,'extended','hyperlinks','off')), ...
        'Progress',progress,'Log',string(failure.message),'ObservationErrors',strings(0,1), ...
        'ElapsedSeconds',toc(clock),'HasFigures',~isempty(figures),'PID',pid, ...
        'SerializationSeconds',0,'WorkerBodySeconds',toc(clock),'ComputationThreads',maxNumCompThreads(),'WorkingDirectory',string(pwd), ...
        'ParentPIDInspectionAvailable',parentInspection,'WorkerStopReason',workerStopReason);
end
writeWorkerMessage(fullfile(directory,'terminal.mat'),message);
if ~isempty(owner)&&isvalid(owner),delete(owner);end
if options.reuseSession,return;end
% A cancelled/deleted client does not leave a worker waiting for an ack.
% With a temporarily blocked but living client, preserve unconsumed results
% on disk after the bounded wait; the client can still import them later.
waiting=tic;
while isfolder(directory)&&~consumed()&&~abandoned()&&parentAlive()&&toc(waiting)<120
    serviceFigures();pause(.1);
end
acknowledged=consumed()||abandoned()||~parentAlive();
if acknowledged,releaseLargeMessages();end
while ~isempty(ownFigures())
    serviceFigures();
    if ~acknowledged&&(consumed()||abandoned()||~parentAlive())
        acknowledged=true;releaseLargeMessages();
    end
    pause(.1);
end
% The OS launcher removes the small remaining logs/preferences only after
% this MATLAB process has released their native file handles.

    function observe(~,~)
        % This callback runs only at the numerical owner's own event points;
        % requesting stop therefore preserves its accepted-state protocol.
        if isfile(fullfile(directory,'stop.mat'))
            try
                signal=load(fullfile(directory,'stop.mat'),'message');stop=signal.message;
                assert(isstruct(stop)&&isscalar(stop)&&mdemat.utils.base.isPlainValue(stop)&& ...
                    all(isfield(stop,{'SourceChanged','Paths','Reason'})), ...
                    'mdemat:experiment:WorkerStop','Invalid stop signal.');
                if stop.SourceChanged&&~sourceSignalSeen
                    sourceSignalSeen=true;stopSeen=true;workerStopReason=string(stop.Reason);
                    owner.sourceChanged(stop.Paths,reason=string(stop.Reason));
                elseif ~stopSeen
                    stopSeen=true;workerStopReason=string(stop.Reason);owner.cancel();
                end
            catch
                if ~sourceSignalSeen
                    sourceSignalSeen=true;stopSeen=true;workerStopReason="UnreadableStopSignal";
                    owner.sourceChanged(strings(0,1),reason="The stop signal could not be read safely.");
                end
            end
        end
        if abandoned()&&~stopSeen
            stopSeen=true;workerStopReason="OwnerReleased";owner.cancel();
        end
        if isempty(lastParent)||toc(lastParent)>1
            lastParent=tic;
            if ~parentAlive(),workerStopReason="ParentExited";owner.cancel();end
        end
        progress=previewValue(owner.Progress);writeProgress(false);
        terminal=ismember(owner.State,["COMPLETED","PARTIAL","CANCELLED","FAILED"]);
        if options.liveVisualization,readViewRequest();end
        publishFrame(terminal);
    end
    function observeFrame(~,~)
        publishFrame(false);
    end
    function publishFrame(terminal)
        if ~options.liveVisualization,return;end
        nodes=options.visualizationMode=="timeNodes";
        if ~terminal&&~nodes&&selectionSequence<=capturedSelection&& ...
                ~isempty(frameClock)&&toc(frameClock)<quietDelay,return;end
        event=struct();time=[];prepared=false;
        if terminal
            if isfield(owner.ObservationReport,'Boundary'),event=owner.ObservationReport.Boundary;end
            if isfield(owner.ObservationReport,'Time'),time=owner.ObservationReport.Time;end
        else
            control=mdemat.common.execution.currentControl();
            if isempty(control),return;end
            interpolationPolicy="";
            if isfield(control.Visualization,'InterpolationPolicy')
                interpolationPolicy=string(control.Visualization.InterpolationPolicy);
            end
            prepared=strcmp(control.CurrentBoundary.Kind,'prepared');
            if prepared
                if ~nodes||interpolationPolicy~="linearSamples",return;end
                event=control.CurrentBoundary;time=event.Time;
            else
                if ~control.HasAcceptedResult,return;end
                event=control.Boundary;time=control.Time;
            end
        end
        [captureState,nodeRequest]=frameCaptureRequest(captureState,time,event);
        support=nodes&&interpolationPolicy=="linearSamples"&& ...
            ~terminal&&ismember(string(event.Kind),["prepared","accepted","sampled"])&& ...
            captureState.NextNode<=numel(captureState.RequestedTimes)&&~captureState.RetentionLimitReached;
        realtime=~nodes&&(isempty(frameClock)||toc(frameClock)>=quietDelay);
        discover=~nodes&&isempty(frameClock);
        sample=nodes&&(~isempty(nodeRequest)||support)||~nodes&& ...
            ((~terminal&&(selectionSequence>capturedSelection||realtime||discover))||terminal&&~finalSamplingAttempted);
        if ~sample,return;end
        sampleClock=tic;samplingClock=[];
        try
            if terminal
                result=owner.Result;if isempty(result),result=owner.PartialResult;end
            else
                result=mdemat.application.experiment.acceptedResult(owner,prepared=prepared);
            end
            if ~isempty(result)
                [views,selected]=physicalFrameViews(result,owner.Definition,selectedViewId);
                if isempty(selected),return;end
                samplingClock=tic;samplingAttempts=samplingAttempts+1;
                if terminal,finalSamplingAttempted=true;end
                previous=lastGeometry;
                if nodes&&~isempty(fieldnames(captureState.PreviousFrame))
                    previous=captureState.PreviousFrame;
                end
                frame=mdemat.application.experiment.captureReferenceFrame(result,views(selected), ...
                    maxPoints=options.maxPlotPoints,sequence=frameSequence+1,previous=previous);
                frame.SelectionSequence=selectionSequence;frame.SourceStamp=owner.SourceStamp;
                frame.AvailableViews=physicalViewChoices(views);
                packets={frame};
                if nodes
                    before=numel(captureState.Frames);
                    [proposed,packets]=captureNodeFrames(captureState,frame,nodeRequest,result,views(selected),interpolationPolicy);
                    for saved=before+1:numel(proposed.Frames)
                        writeWorkerMessage(fullfile(directory,sprintf('capture-%04d.mat',saved)), ...
                            proposed.Frames{saved},compress=false);
                    end
                    if numel(proposed.Frames)>before||proposed.RetentionLimitReached
                        publishCaptures(proposed);
                    end
                    captureState=proposed;
                    if captureState.RetentionLimitReached
                        frameError=captureState.RetentionError;
                        if ~ismember(frameError,frameErrors),frameErrors(end+1,1)=frameError;end
                    end
                end
                for packetIndex=1:numel(packets)
                    packet=packets{packetIndex};frameSequence=packet.Sequence;
                    [geometry,value]=splitFrame(packet);
                    if geometryId~=string(packet.GeometryId)
                        writeWorkerMessage(fullfile(directory,'geometry.mat'),geometry,compress=false);
                        geometryId=string(packet.GeometryId);geometryWrites=geometryWrites+1;lastGeometry=geometry;
                    end
                    writeWorkerMessage(fullfile(directory,'frame.mat'),value,compress=false);
                    valueWrites=valueWrites+1;
                    if ~captureState.RetentionLimitReached,frameError="";end
                    capturedSelection=selectionSequence;
                    if terminal,finalFrameCaptured=true;end
                end
            end
        catch failure
            if ~isempty(samplingClock),samplingFailures=samplingFailures+1;end
            entry=string(failure.identifier)+": "+string(failure.message);frameError=entry;
            if ~ismember(entry,frameErrors)&&numel(frameErrors)<32,frameErrors(end+1,1)=entry;end
        end
        if ~isempty(samplingClock)
            lastSamplingSeconds=toc(samplingClock);samplingSeconds=samplingSeconds+lastSamplingSeconds;
            pacing=mdemat.utils.visual.framePacing(lastSamplingSeconds, ...
                options.visualizationInterval,options.visualizationFraction,pacing);
            quietDelay=pacing.QuietSeconds;frameClock=tic;
        end
        frameSeconds=frameSeconds+toc(sampleClock);
    end
    function publishCaptures(state)
        value=struct('Schema','MdeMat.capturedFrames','Version','1.0.0', ...
            'SourceStamp',owner.SourceStamp,'Count',numel(state.Frames),'Report',frameCaptureReport(state));
        writeWorkerMessage(fullfile(directory,'captures.mat'),value,compress=false);
    end
    function value=attachFrames(value)
        if options.visualizationMode~="timeNodes",return;end
        value.Details.DisplayFrames=captureState.Frames;
        value.Details.FrameCaptureReport=frameCaptureReport(captureState);
    end
    function readViewRequest()
        if ~isempty(lastViewProbe)&&toc(lastViewProbe)<.1,return;end
        lastViewProbe=tic;
        file=fullfile(directory,'view.mat');info=dir(file);
        if isempty(info),return;end
        signature=[info.datenum,info.bytes];
        if isequal(signature,lastViewWrite),return;end
        try
            data=load(file,'message');value=data.message;
            assert(isstruct(value)&&isscalar(value)&&mdemat.utils.base.isPlainValue(value)&& ...
                all(isfield(value,{'Schema','Version','Sequence','ViewId','SourceStamp'}))&& ...
                string(value.Schema)=="MdeMat.workerView"&&string(value.Version)=="1.0.0"&& ...
                string(value.SourceStamp)==owner.SourceStamp, ...
                'mdemat:experiment:WorkerView','The view command belongs to another invocation or source.');
            validateattributes(value.Sequence,{'double'},{'scalar','integer','finite','positive'});
            assert((ischar(value.ViewId)||isstring(value.ViewId))&&isscalar(string(value.ViewId)), ...
                'mdemat:experiment:WorkerView','A view identifier must be scalar text.');
            if value.Sequence>selectionSequence
                selectedViewId=string(value.ViewId);selectionSequence=value.Sequence;
            end
            lastViewWrite=signature;
        catch failure
            entry=string(failure.identifier)+": "+string(failure.message);
            if ~ismember(entry,frameErrors)&&numel(frameErrors)<32,frameErrors(end+1,1)=entry;end
        end
    end
    function writeProgress(force)
        if ~force&&~isempty(lastNotice)&&toc(lastNotice)<.25,return;end
        sequence=sequence+1;
        log=strings(0,1);if ~isempty(owner)&&isvalid(owner),log=owner.Log;end
        current=struct('Schema','MdeMat.workerProgress','Version','1.0.0', ...
            'Sequence',sequence,'PID',pid,'Progress',progress,'Log',log, ...
            'WorkerBodyElapsedSeconds',toc(clock),'ComputationThreads',maxNumCompThreads(), ...
            'FrameError',frameError,'ObservationErrors',frameErrors);
        writeWorkerMessage(fullfile(directory,'progress.mat'),current,compress=~options.reuseSession);lastNotice=tic;
    end
    function yes=parentAlive()
        yes=true;
        if options.reuseSession,parentInspection=false;return;end
        if ~isfinite(parentPID)||~parentInspection,return;end
        try
            reference=javaMethod('of','java.lang.ProcessHandle',int64(parentPID));
            yes=reference.isPresent()&&reference.get().isAlive();
        catch
            % Older JVMs do not expose ProcessHandle. Explicit client-delete
            % signals still work; do not mistake absent JVM support for a
            % vanished parent or silently terminate a user's calculation.
            parentInspection=false;
        end
    end
    function yes=consumed(),yes=isfile(fullfile(directory,'consumed.request'));end
    function yes=abandoned()
        yes=isfile(fullfile(directory,'abandon.request'));
        if options.reuseSession&&strlength(options.sessionDirectory)>0
            yes=yes||isfile(fullfile(options.sessionDirectory,'abandon.request'))|| ...
                isfile(fullfile(options.sessionDirectory,'shutdown.request'));
        end
    end
    function figures=ownFigures()
        figures=setdiff(findall(groot,'Type','figure'),initialFigures);
        figures=figures(isgraphics(figures,'figure'));
    end
    function serviceFigures()
        closeRequest=fullfile(directory,'close-figures.request');
        if isfile(closeRequest)
            delete(closeRequest);
            for closingFigure=reshape(ownFigures(),1,[]),close(closingFigure);end
            return;
        end
        file=fullfile(directory,'show.request');if ~isfile(file),return;end
        delete(file);
        for showingFigure=reshape(ownFigures(),1,[])
            showingFigure.Visible='on';
            try,figure(showingFigure);catch,end
        end
        drawnow limitrate
    end
    function releaseLargeMessages()
        for name=["terminal.mat","progress.mat","request.mat"]
            file=fullfile(directory,name);if isfile(file),try,delete(file);catch,end;end
        end
    end
end

function choices=physicalViewChoices(views)
choices=repmat(struct('Id',"",'Title',"",'Kind',"",'Note',""),1,numel(views));
for k=1:numel(views)
    choices(k)=struct('Id',string(views(k).Id),'Title',string(views(k).Title), ...
        'Kind',string(views(k).Kind),'Note',string(views(k).Note));
end
end

function value=normalizePath(value)
value=replace(string(value),'\','/');if ispc,value=lower(value);end
end

function output=previewValue(value)
% Keep progress IPC bounded to metadata. This never examines object fields.
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    if numel(value)>4096
        output=struct('ValueOmitted',true,'Class',class(value),'Size',size(value));
    else
        output=value;
    end
elseif iscell(value)
    if numel(value)>64,output=struct('ValueOmitted',true,'Class','cell','Size',size(value));return;end
    output=value;
    for index=1:numel(value),output{index}=previewValue(value{index});end
elseif isstruct(value)
    if numel(value)>64,output=struct('ValueOmitted',true,'Class','struct','Size',size(value));return;end
    output=value;
    for index=1:numel(value)
        for key=fieldnames(value).',output(index).(key{1})=previewValue(value(index).(key{1}));end
    end
else
    output=struct('ValueOmitted',true,'Class',class(value));
end
end

function [geometry,value]=splitFrame(frame)
% Geometry is an independently committed record. A client that missed the
% first value frame can still reconstruct the latest complete sampled view.
geometry=frame;value=frame;
if isstruct(geometry.Data.Samples)&&~isempty(geometry.Data.Samples)
    geometry.Data.Samples=rmfield(geometry.Data.Samples,'Values');
    value.Data.Samples=struct('Values',frame.Data.Samples.Values);
end
geometry.Data.X=[];geometry.Data.Y=[];geometry.Data.Time=[];geometry.Data.OriginalPoints=[];
if isfield(geometry.Data,'References'),geometry.Data.References=struct([]);end
value.Data.Phase=frame.Data.Phase;value.Data.Stem=frame.Data.Stem;
end

function restoreWorkerEnvironment(directory,search,threads,stream,initialFigures,reused)
if ~reused,return;end
for handle=reshape(setdiff(findall(groot,'Type','figure'),initialFigures),1,[])
    if isgraphics(handle),delete(handle);end
end
if isfolder(directory),cd(directory);end
path(search);maxNumCompThreads(threads);rng(stream);
end
