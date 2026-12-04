classdef ExperimentRun < handle
    %EXPERIMENTRUN Own one example invocation and its observable lifecycle.
    %   RUN executes synchronously. QUEUE(ISOLATED=true) launches an owned
    %   MATLAB process so numerical kernels cannot block the desktop thread.
    %   QUEUE() retains the local event-thread mode for programmatic clients.
    %   Stops are honored at committed step/case/solve boundaries. Partial
    %   results retain this invocation's accepted data and completed tables.
    %   An atomic numerical solve cannot be interrupted inside its kernel.
    properties (SetAccess=private)
        State (1,1) string = "IDLE"
        Definition (1,1) struct = struct()
        Parameters (1,1) struct = struct()
        EffectiveParameters (1,1) struct = struct()
        OptionResolution (1,1) struct = struct()
        Result = []
        PartialResult = []
        LastSuccessfulResult = []
        LastSuccessfulReport (1,1) struct = struct()
        ObservationReport (1,1) struct = struct()
        Error (1,1) struct = struct()
        Progress (1,1) struct = struct()
        Log (:,1) string = strings(0,1)
        CancelRequested (1,1) logical = false
        CapturedFrames cell = cell(0,1)
        FrameCaptureReport (1,1) struct = struct()
        LatestFrame (1,1) struct = struct()
        FrameSequence (1,1) double = 0
        FrameError (1,1) string = ""
        LiveViews = struct('Id',{},'Title',{},'Kind',{},'Note',{})
        RequestedViewId (1,1) string = ""
        ViewRequestSequence (1,1) double = 0
        ObservationErrors (:,1) string = strings(0,1)
        WorkerInfo (1,1) struct = struct('Isolated',false,'Directory',"", ...
            'PID',NaN,'StartedUTC',"",'HasFigures',false,'ExitCode',NaN,'ResultConsumed',false, ...
            'RequestedThreads',NaN,'ThreadLimit',NaN, ...
            'Persistent',false,'SessionDirectory',"",'RecoveryDirectory',"", ...
            'ProcessReused',false,'ColdStartup',false)
    end
    properties (Dependent,SetAccess=private)
        ElapsedSeconds
        SourceStamp
    end
    properties (Access=private)
        QueueTimer = []
        Clock = []
        Duration (1,1) double = 0
        RuntimeControl = []
        LastProgressNotice = []
        LastSampleNotice = []
        AwaitFirstProgress = true
        AwaitFirstAccepted = true
        SourceIdentity = struct()
        DetectedSourceChanges = strings(0,1)
        SourcePreparationSeconds = 0
        SourceInterruption = false
        SourceChangeReason = ""
        ExpectedSourceStamp = ""
        SuppressNativePlot (1,1) logical = false
        WorkerProcess = []
        WorkerTimer = []
        WorkerLease = []
        WorkerTerminalRetries = 0
        WorkerProgressSequence = -1
        WorkerPolling = false
        WorkerSession = []
        SharedJobId (1,1) string = ""
        FrameGeometry (1,1) struct = struct()
        FrameSourceStamp (1,1) string = ""
        RuntimeSourceState = []
        QueuedMaxPlotPoints (1,1) double = 12000
        QueuedVisualizationMode (1,1) string = "realtime"
        QueuedVisualizationTimes double = []
        NotifyAcceptedFrames (1,1) logical = false
        LocalFrameCapture (1,1) logical = false
        CapturePolicy (1,1) struct = struct()
        CapturePointBudget (1,1) double = 12000
        CaptureIndexSignature double = []
        CapturedFrameBytes (1,1) double = 0
    end
    events
        Changed
        AcceptedBoundary
    end
    methods
        function obj=ExperimentRun(request,options)
            arguments
                request = []
                options.sourceStamp (1,1) string = ""
                options.suppressNativePlot (1,1) logical = false
            end
            if nargin==0,return;end
            obj.configure(request,sourceStamp=options.sourceStamp,suppressNativePlot=options.suppressNativePlot);
        end
        function configure(obj,request,options)
            arguments
                obj
                request
                options.sourceStamp (1,1) string = ""
                options.suppressNativePlot (1,1) logical = false
            end
            obj.assertIdle();
            assert(isstruct(request)&&isscalar(request)&&all(isfield(request,{'Id','Parameters'})), ...
                'mdemat:experiment:Request','Supply a validated example request.');
            reviewed=[];if isfield(request,'Configuration'),reviewed=request.Configuration;end
            request=mdemat.application.experiment.validateRequest(request.Id,request.Parameters);
            if ~isempty(reviewed),verifyOptionsBinding(request.Configuration,reviewed);end
            obj.releaseTimer();obj.releaseWorker();obj.Definition=request.Definition;obj.Parameters=request.Parameters;
            obj.EffectiveParameters=request.EffectiveParameters;obj.OptionResolution=request.Configuration;
            obj.SuppressNativePlot=options.suppressNativePlot;
            obj.WorkerInfo=emptyWorkerInfo();
            obj.LatestFrame=struct();obj.FrameSequence=0;obj.FrameError="";obj.FrameGeometry=struct();
            obj.LiveViews=struct('Id',{},'Title',{},'Kind',{},'Note',{});
            obj.RequestedViewId="";obj.ViewRequestSequence=0;
            obj.FrameSourceStamp="";
            obj.ExpectedSourceStamp=options.sourceStamp;
            obj.QueuedMaxPlotPoints=12000;obj.QueuedVisualizationMode="realtime";obj.QueuedVisualizationTimes=[];
            obj.CapturedFrames=cell(0,1);obj.FrameCaptureReport=struct();
            obj.State="IDLE";obj.Result=[];obj.PartialResult=[];obj.Error=struct();obj.Progress=struct();
            obj.ObservationReport=struct();
            obj.CancelRequested=false;obj.Clock=[];obj.Duration=0;
            obj.LastProgressNotice=[];obj.LastSampleNotice=[];obj.AwaitFirstProgress=true;obj.AwaitFirstAccepted=true;
            obj.Log=strings(0,1);obj.ObservationErrors=strings(0,1);
            obj.publish("Ready: "+obj.Definition.Name);
        end
        function queue(obj,options)
            arguments
                obj
                options.isolated (1,1) logical = false
                options.workerThreads (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1
                options.session = []
                options.autoPoll (1,1) logical = true
                options.liveVisualization (1,1) logical = false
                options.maxPlotPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPlotPoints,16)} = 12000
                options.visualizationInterval (1,1) double {mustBePositive,mustBeFinite} = .5
                options.visualizationFraction (1,1) double {mustBePositive,mustBeFinite,mustBeLessThanOrEqual(options.visualizationFraction,1)} = .25
                options.visualizationMode (1,1) string {mustBeMember(options.visualizationMode,["realtime","timeNodes"])}
                options.visualizationTimes double
            end
            [policy,options]=resolveFrameCapturePolicy(obj.EffectiveParameters,options);
            obj.assertIdle();obj.requireConfigured();
            reviewed=mdemat.application.experiment.validateRequest(obj.Definition.Id,obj.Parameters);
            verifyOptionsBinding(reviewed.Configuration,obj.OptionResolution);
            obj.releaseTimer();obj.releaseWorker();obj.WorkerInfo=emptyWorkerInfo();
            obj.resetAttempt();obj.QueuedMaxPlotPoints=options.maxPlotPoints;
            obj.QueuedVisualizationMode=options.visualizationMode;obj.QueuedVisualizationTimes=options.visualizationTimes;
            obj.CapturePolicy=policy;obj.FrameCaptureReport=frameCaptureReport(policy);obj.State="QUEUED";
            try
                if options.isolated
                    if isempty(options.session),obj.publish("Starting an independent MATLAB worker; the desktop remains available.");
                    else,obj.publish("Submitting to the GUI-owned numerical MATLAB session.");end
                    if obj.State=="QUEUED"
                        if isempty(options.session),obj.startWorker(options);
                        else,obj.startSharedWorker(options);end
                    end
                    return;
                end
                obj.QueueTimer=timer('ExecutionMode','singleShot','StartDelay',0.05, ...
                    'Name','MdeMat experiment','TimerFcn',@(~,~)obj.runQueued(), ...
                    'StopFcn',@(source,~)delete(source));
                obj.publish("Queued; MATLAB executes on its event thread.");
                if obj.State=="QUEUED",start(obj.QueueTimer);end
            catch failure
                obj.releaseTimer();obj.releaseWorker();obj.recordFailure(failure);rethrow(failure);
            end
        end
        function selectLiveView(obj,id)
            %SELECTLIVEVIEW Request one physical variable at an accepted boundary.
            % Numerical coefficients, methods and clocks are unchanged. A
            % monotonically increasing request rejects in-flight old views.
            arguments
                obj
                id (1,1) string
            end
            assert(obj.WorkerInfo.Isolated&&ismember(obj.State,["QUEUED","RUNNING"]), ...
                'mdemat:experiment:LiveViewInactive','Live view selection needs an active isolated experiment.');
            assert(ismember(id,string({obj.LiveViews.Id})), ...
                'mdemat:experiment:LiveView','Select an available physical variable or direction.');
            next=obj.ViewRequestSequence+1;
            assert(isfolder(obj.WorkerInfo.Directory),'mdemat:experiment:WorkerDirectory','The active job is no longer available.');
            writeWorkerMessage(fullfile(obj.WorkerInfo.Directory,'view.mat'),struct('Schema','MdeMat.workerView','Version','1.0.0', ...
                'Sequence',next,'ViewId',id,'SourceStamp',obj.FrameSourceStamp));
            obj.ViewRequestSequence=next;obj.RequestedViewId=id;
        end
        function pollWorker(obj)
            %POLLWORKER Consume bounded progress or the single terminal result.
            % The timer performs file reads only; it never runs a solver.
            if obj.WorkerPolling||~obj.WorkerInfo.Isolated||~ismember(obj.State,["RUNNING","QUEUED"]),return;end
            % MATLAB event callbacks can reenter at graphics/constructor
            % yield points. A manual poll and the owned timer must never
            % import the same terminal result concurrently.
            obj.WorkerPolling=true;pollGuard=onCleanup(@()obj.endWorkerPoll()); %#ok<NASGU>
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession)
                obj.WorkerSession.poll();
                if isfinite(obj.WorkerSession.PID)&&obj.WorkerSession.PID>0
                    obj.WorkerInfo.PID=obj.WorkerSession.PID;
                    if obj.WorkerProgressSequence<0&&isfield(obj.Progress,'Phase')&&string(obj.Progress.Phase)=="WorkerStartup"
                        obj.Progress.Phase='WorkerPreparation';obj.publish("");
                    end
                end
            end
            directory=char(obj.WorkerInfo.Directory);
            if obj.WorkerProgressSequence<0&&obj.ElapsedSeconds>180&& ...
                    ~isempty(obj.WorkerProcess)&&obj.WorkerProcess.isAlive()
                startupDirectory=string(directory);marker="progress.mat";
                if obj.WorkerInfo.Persistent,startupDirectory=obj.WorkerInfo.SessionDirectory;marker="session-state.mat";end
                if ~isfile(fullfile(startupDirectory,marker))
                    % The launcher checks the same marker again. A race
                    % with startup can never kill an already-started job.
                    writeWorkerMessage(fullfile(startupDirectory,'abort-startup.request'),struct('Requested',true));
                    obj.failWorker('mdemat:experiment:WorkerStartupTimeout', ...
                        "The owned MATLAB process did not reach its startup marker within 180 seconds. "+obj.workerLogTail());
                else
                    obj.failWorker('mdemat:experiment:WorkerPreparationTimeout', ...
                        "The running numerical process did not prepare this job within 180 seconds; a cooperative stop was requested. "+obj.workerLogTail());
                end
                return;
            end
            if obj.CancelRequested&&~isfile(fullfile(directory,'stop.mat'))
                obj.writeWorkerSignal('stop.mat',struct('SourceChanged',obj.SourceInterruption, ...
                    'Paths',obj.DetectedSourceChanges,'Reason',obj.SourceChangeReason));
            end
            obj.pollFrame(directory);obj.pollCapturedFrames(directory);
            terminal=fullfile(directory,'terminal.mat');
            if isfile(terminal)
                try
                    data=load(terminal,'message');message=data.message;
                    assert(isstruct(message)&&isscalar(message)&&isfield(message,'Schema')&& ...
                        string(message.Schema)=="MdeMat.workerTerminal"&& ...
                        mdemat.utils.base.isPlainValue(message), ...
                        'mdemat:experiment:WorkerProtocol','Invalid worker terminal record.');
                    % Terminal commit follows the worker's final frame. A
                    % frame published after the earlier progress poll must
                    % be read before importing/consuming removes the job.
                    obj.pollFrame(directory);obj.pollCapturedFrames(directory);
                    obj.importWorkerTerminal(message);
                    return;
                catch failure
                    obj.WorkerTerminalRetries=obj.WorkerTerminalRetries+1;
                    if obj.WorkerTerminalRetries<4,return;end
                    obj.failWorker('mdemat:experiment:WorkerResult', ...
                        "The worker result could not be imported: "+string(failure.message));
                    return;
                end
            end
            progress=fullfile(directory,'progress.mat');
            if isfile(progress)
                try
                    data=load(progress,'message');message=data.message;
                    if ~isstruct(message)||~isscalar(message)||~isfield(message,'Sequence')|| ...
                            ~isfield(message,'Progress')||~mdemat.utils.base.isPlainValue(message)
                        error('mdemat:experiment:WorkerProtocol','Invalid worker progress record.');
                    end
                    if message.Sequence>obj.WorkerProgressSequence
                        obj.WorkerProgressSequence=message.Sequence;obj.Progress=message.Progress;
                        if isfield(message,'Log'),obj.Log=message.Log;end
                        if isfield(message,'PID'),obj.WorkerInfo.PID=message.PID;end
                        if isfield(message,'ComputationThreads'),obj.WorkerInfo.ThreadLimit=message.ComputationThreads;end
                        if isfield(message,'FrameError'),obj.FrameError=string(message.FrameError);end
                        if isfield(message,'ObservationErrors'),obj.ObservationErrors=string(message.ObservationErrors);end
                        obj.publish("");
                        if ~isvalid(obj),return;end
                    end
                catch failure
                    % A replaced progress file may disappear between stat
                    % and load. Final results have a separate strict gate.
                    entry=string(failure.identifier)+": "+string(failure.message);
                    if isempty(obj.ObservationErrors)||obj.ObservationErrors(end)~=entry
                        obj.ObservationErrors(end+1,1)=entry;
                        if numel(obj.ObservationErrors)>50,obj.ObservationErrors=obj.ObservationErrors(end-49:end);end
                    end
                end
            end
            if ~isempty(obj.WorkerProcess)&&~obj.WorkerProcess.isAlive()
                obj.WorkerInfo.ExitCode=double(obj.WorkerProcess.exitValue());
                obj.failWorker('mdemat:experiment:WorkerExited', ...
                    "The MATLAB worker exited without a terminal result (exit "+obj.WorkerInfo.ExitCode+"). "+obj.workerLogTail());
            end
        end
        function showWorkerFigures(obj)
            %SHOWWORKERFIGURES Request only this worker's independent figures.
            if ~obj.WorkerInfo.Isolated||~obj.WorkerInfo.HasFigures|| ...
                    isempty(obj.WorkerProcess)||~obj.WorkerProcess.isAlive()
                error('mdemat:experiment:WorkerFigures','The independent worker has no remaining live figures.');
            end
            writeWorkerMessage(fullfile(obj.WorkerInfo.Directory,'show.request'),struct('Requested',true));
        end
        function closeWorkerFigures(obj)
            %CLOSEWORKERFIGURES Explicitly request closing this worker's plots.
            % Completed workers retain user figures, not a numerical lease.
            % Closing is deliberate; deleting the desktop never does it.
            obj.assertIdle();
            if ~obj.WorkerInfo.Isolated||~obj.WorkerInfo.HasFigures|| ...
                    isempty(obj.WorkerProcess)||~obj.WorkerProcess.isAlive(),return;end
            writeWorkerMessage(fullfile(obj.WorkerInfo.Directory,'close-figures.request'),struct('Requested',true));
        end
        function result=run(obj,options)
            arguments
                obj
                options.throwOnFailure (1,1) logical = true
                options.maxPlotPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPlotPoints,2)} = 12000
                options.visualizationMode (1,1) string {mustBeMember(options.visualizationMode,["realtime","timeNodes"])}
                options.visualizationTimes double
                options.notifyAcceptedFrames (1,1) logical = false
            end
            [policy,options]=resolveFrameCapturePolicy(obj.EffectiveParameters,options);
            if obj.State=="RUNNING"
                error('mdemat:experiment:Busy','An experiment is already running.');
            end
            obj.requireConfigured();obj.releaseTimer();obj.releaseWorker();obj.WorkerInfo=emptyWorkerInfo();obj.resetAttempt();
            obj.CapturePolicy=policy;obj.FrameCaptureReport=frameCaptureReport(policy);
            obj.CapturePointBudget=options.maxPlotPoints;obj.NotifyAcceptedFrames=options.notifyAcceptedFrames;
            obj.LocalFrameCapture=options.visualizationMode=="timeNodes"&&~options.notifyAcceptedFrames;
            result=[];
            try
                % One process-wide lease prevents observers and MATLAB path
                % scopes from crossing during reentrant GUI callbacks.
                lease=runLease('acquire'); %#ok<NASGU> Releasing the value ends the exclusive scope.
                request=mdemat.application.experiment.validateRequest(obj.Definition.Id,obj.Parameters);
                verifyOptionsBinding(request.Configuration,obj.OptionResolution);
                obj.Definition=request.Definition;obj.Parameters=request.Parameters;
                obj.EffectiveParameters=request.EffectiveParameters;
                callerPath=path;callerDirectory=pwd;
                environment=onCleanup(@()restoreEnvironment(callerPath,callerDirectory));
                control=mdemat.common.execution.RunControl(@(event)obj.observeBoundary(event));
                control.addVisualization('ReferencePointBudget',options.maxPlotPoints);
                obj.RuntimeControl=control;
                sourceClock=tic;
                [catalog,source]=mdemat.application.experiment.refreshExampleCatalog(obj.RuntimeSourceState,force=true);
                source=mdemat.application.experiment.refreshRuntime(catalog,source);
                if isempty(obj.RuntimeSourceState)&&~source.RequiresNewSession
                    % The first inspection cannot reconstruct bytes of a
                    % function already cached by an unrelated direct call.
                    % Verify only this exact trusted ordinary entry cache.
                    probe=source;probe.SourceChanges=string(obj.Definition.RelativePath);
                    probe=mdemat.application.experiment.refreshRuntime(obj.Definition,probe);
                    source.RequiresNewSession=probe.RequiresNewSession;
                    source.ClearedEntrypoints=probe.ClearedEntrypoints;
                    source.RestartChanges=probe.RestartChanges;
                    source.Diagnostics=probe.Diagnostics;
                end
                obj.RuntimeSourceState=source;obj.SourceIdentity=source;
                obj.SourcePreparationSeconds=toc(sourceClock);
                if obj.SourceIdentity.RequiresNewSession
                    error('mdemat:experiment:NewSessionRequired', ...
                        'Saved definitions differ from loaded classes. Start an independent MATLAB session before running.');
                end
                if strlength(obj.ExpectedSourceStamp)>0&&obj.SourceIdentity.Stamp~=obj.ExpectedSourceStamp
                    error('mdemat:experiment:SourceChangedBeforeRun', ...
                        'Saved source changed after the interface was configured. Refresh and review the parameters before rerunning.');
                end
                executionScope=mdemat.common.execution.controlScope(control); %#ok<NASGU>
                observation=mdemat.utils.analyze.observeProgress(@(value)obj.observe(value)); %#ok<NASGU> Subscription lifetime.
                obj.State="RUNNING";obj.Clock=tic;
                obj.publish("Running: "+obj.Definition.Name);
                control.throwIfStopped();
                control.phase('Numerics');
                candidate=obj.invoke();validateResult(candidate);
                candidate=mdemat.application.experiment.captureReferenceResult(candidate,maxPoints=options.maxPlotPoints);
                control.boundary(struct('Kind','solved','Time',[],'Status','COMPLETED'),candidate,candidate.Report);
                control.throwIfStopped();
                candidate=obj.attachCapturedFrames(candidate);
                obj.ObservationReport=control.finish('COMPLETED',obj.configuration());
                obj.attachSourceReport();
                obj.Progress.Memory=control.memoryObservation();obj.RuntimeControl=[];
                clear executionScope observation environment lease
                obj.Result=candidate;obj.LastSuccessfulResult=candidate;result=candidate;
                obj.LastSuccessfulReport=mdemat.application.experiment.scientificReport(candidate, ...
                    observation=obj.ObservationReport);
                obj.finish("COMPLETED","Completed; scientific acceptance is described by the result report.");
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    status="CANCELLED";
                    if control.HasAcceptedResult,status="PARTIAL";end
                    obj.ObservationReport=control.finish(status,obj.configuration());
                    obj.attachSourceReport();
                    obj.Progress.Memory=control.memoryObservation();obj.RuntimeControl=[];
                    if control.HasAcceptedResult
                        obj.PartialResult=obj.attachCapturedFrames(obj.makePartial(control,options.maxPlotPoints));
                    end
                    result=obj.PartialResult;
                    clear executionScope observation environment lease
                    obj.finish(status,"Stopped at a committed numerical boundary; accepted data and completed tables are retained.");
                else
                    if exist('control','var')
                        obj.ObservationReport=control.finish('FAILED',obj.configuration());
                        obj.attachSourceReport();
                        obj.Progress.Memory=control.memoryObservation();obj.RuntimeControl=[];
                        if control.HasAcceptedResult
                            obj.PartialResult=obj.attachCapturedFrames(obj.makePartial(control,options.maxPlotPoints));
                        end
                    end
                    clear executionScope observation environment lease
                    obj.recordFailure(failure);
                    if options.throwOnFailure,rethrow(failure);end
                end
            end
        end
        function cancel(obj)
            if obj.State=="QUEUED"
                obj.CancelRequested=true;obj.releaseTimer();
                control=mdemat.common.execution.RunControl();control.requestStop();
                obj.ObservationReport=control.finish('CANCELLED',obj.configuration());
                obj.ObservationReport.ElapsedSeconds=0;
                if obj.SourceInterruption
                    obj.ObservationReport.Reason='SourceChangedBeforeStart';
                    obj.ObservationReport.SourceIdentity=struct('StartStamp',obj.ExpectedSourceStamp, ...
                        'EndStamp',"not-invoked",'Consistent',false,'ChangedFiles',obj.DetectedSourceChanges, ...
                        'ChangeReason',obj.SourceChangeReason,'Scope','Cancelled before numerical invocation.');
                end
                obj.finish("CANCELLED","Queued invocation cancelled before execution.");
            elseif obj.State=="RUNNING"&&~obj.CancelRequested
                obj.CancelRequested=true;
                if obj.WorkerInfo.Isolated
                    obj.writeWorkerSignal('stop.mat',struct('SourceChanged',obj.SourceInterruption, ...
                        'Paths',obj.DetectedSourceChanges,'Reason',obj.SourceChangeReason));
                end
                if ~isempty(obj.RuntimeControl),obj.RuntimeControl.requestStop();end
                obj.publish("Stop requested; the next committed numerical boundary will retain accepted results.");
            end
        end
        function sourceChanged(obj,paths,options)
            % GUI source polling runs only at MATLAB event boundaries. Keep
            % committed data and stop before continuing with edited sources.
            arguments
                obj
                paths
                options.reason (1,1) string = "Saved production source changed."
            end
            if ~ismember(obj.State,["RUNNING","QUEUED"]),return;end
            obj.SourceInterruption=true;obj.SourceChangeReason=options.reason;
            obj.DetectedSourceChanges=unique([obj.DetectedSourceChanges(:);string(paths(:))]);
            obj.cancel();obj.publish("Source edits detected; accepted results are retained. Rerun from the refreshed source.");
            if obj.WorkerInfo.Isolated&&obj.State=="RUNNING"
                obj.writeWorkerSignal('stop.mat',struct('SourceChanged',true, ...
                    'Paths',obj.DetectedSourceChanges,'Reason',obj.SourceChangeReason));
            end
        end
        function value=get.ElapsedSeconds(obj)
            value=obj.Duration;
            if obj.State=="RUNNING"&&~isempty(obj.Clock),value=toc(obj.Clock);end
        end
        function value=get.SourceStamp(obj)
            value="";
            if isfield(obj.SourceIdentity,'Stamp'),value=string(obj.SourceIdentity.Stamp);end
            if strlength(value)==0&&isfield(obj.ObservationReport,'SourceIdentity')&& ...
                    isfield(obj.ObservationReport.SourceIdentity,'StartStamp')
                value=string(obj.ObservationReport.SourceIdentity.StartStamp);
            end
        end
        function result=resultForDisplay(obj)
            result=obj.Result;
            if isempty(result),result=obj.PartialResult;end
        end
        function delete(obj)
            % The UI must defer deletion while RUNNING. A pending timer is
            % owned here and never survives an idle controller's destruction.
            if obj.State=="RUNNING"
                obj.CancelRequested=true;
                if ~isempty(obj.RuntimeControl),obj.RuntimeControl.requestStop();end
                if obj.WorkerInfo.Isolated
                    obj.writeWorkerSignal('stop.mat',struct('SourceChanged',false,'Paths',strings(0,1),'Reason',"OwnerDeleted"));
                    obj.writeWorkerSignal('abandon.request',struct('Requested',true));
                    if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession),obj.WorkerSession.abandon(obj.SharedJobId);end
                end
            end
            obj.releaseTimer();obj.releaseWorker();
        end
    end
    methods (Hidden)
        function inheritWorkerSource(obj)
            % Internal dispatcher handoff has no caller-supplied snapshot.
            % Outside that process-local scope this operation is a no-op.
            obj.assertIdle();source=workerSourceState("read");
            if ~isempty(source),obj.RuntimeSourceState=source;end
        end
        function commitWorkerSource(obj)
            % Keep only the actual START inspection, never results/history.
            % The next owner must still detect edits made during this run.
            assert(isempty(mdemat.common.execution.currentControl()), ...
                'mdemat:experiment:WorkerSourceWhileRunning','Source handoff requires a released numerical scope.');
            workerSourceState("commit",obj.RuntimeSourceState);
        end
    end
    methods (Access=private)
        function assertIdle(obj)
            if ismember(obj.State,["RUNNING","QUEUED"])
                error('mdemat:experiment:Busy','Finish or cancel the current invocation before reconfiguring it.');
            end
        end
        function requireConfigured(obj)
            if ~isfield(obj.Definition,'Id')
                error('mdemat:experiment:NotConfigured','Choose an example before running.');
            end
        end
        function resetAttempt(obj)
            obj.Result=[];obj.PartialResult=[];obj.ObservationReport=struct();obj.Error=struct();obj.Progress=struct();obj.CancelRequested=false;
            obj.Clock=[];obj.Duration=0;
            obj.LastProgressNotice=[];obj.LastSampleNotice=[];obj.AwaitFirstProgress=true;obj.AwaitFirstAccepted=true;
            obj.SourceIdentity=struct();obj.DetectedSourceChanges=strings(0,1);
            obj.CapturedFrames=cell(0,1);obj.FrameCaptureReport=struct();
            obj.NotifyAcceptedFrames=false;obj.LocalFrameCapture=false;obj.CapturePolicy=struct();
            obj.CaptureIndexSignature=[];obj.CapturedFrameBytes=0;
            obj.LatestFrame=struct();obj.FrameSequence=0;obj.FrameError="";obj.FrameGeometry=struct();
            obj.LiveViews=struct('Id',{},'Title',{},'Kind',{},'Note',{});
            obj.RequestedViewId="";obj.ViewRequestSequence=0;
            obj.FrameSourceStamp="";
            obj.SourcePreparationSeconds=0;
            obj.SourceInterruption=false;obj.SourceChangeReason="";
            obj.WorkerTerminalRetries=0;obj.WorkerProgressSequence=-1;
        end
        function startWorker(obj,options)
            if ~usejava('jvm')
                error('mdemat:experiment:WorkerUnavailable','Independent execution requires the MATLAB JVM. Use run() for synchronous execution.');
            end
            obj.WorkerLease=runLease('acquire');
            request=struct('Id',obj.Definition.Id,'Parameters',obj.Parameters,'Configuration',obj.OptionResolution, ...
                'SourceStamp',obj.ExpectedSourceStamp,'ParentPID',feature('getpid'),'WorkerThreads',options.workerThreads, ...
                'WorkingDirectory',string(pwd),'LiveVisualization',options.liveVisualization, ...
                'MaxPlotPoints',options.maxPlotPoints,'VisualizationInterval',options.visualizationInterval, ...
                'VisualizationFraction',options.visualizationFraction, ...
                'VisualizationMode',options.visualizationMode,'VisualizationTimes',options.visualizationTimes);
            [process,directory]=launchExperimentWorker(request);
            obj.WorkerProcess=process;
            % The owned launcher and the numerical MATLAB have different
            % PIDs. Progress supplies the actual numerical-process identity.
            pid=NaN;
            obj.WorkerInfo=struct('Isolated',true,'Directory',string(directory), ...
                'PID',pid,'StartedUTC',string(datetime('now',TimeZone='UTC')), ...
                'HasFigures',false,'ExitCode',NaN,'ResultConsumed',false,'RequestedThreads',options.workerThreads,'ThreadLimit',NaN, ...
                'Persistent',false,'SessionDirectory',"",'RecoveryDirectory',"", ...
                'ProcessReused',false,'ColdStartup',true);
            obj.State="RUNNING";obj.Clock=tic;
            obj.Progress=struct('Phase','WorkerStartup','Status','RUNNING','AcceptedStep',0, ...
                'Time',[],'CompletedCases',0,'RequestedCases',0,'ElapsedSeconds',0);
            if options.autoPoll,obj.startWorkerTimer();end
            obj.publish("Independent MATLAB worker started; startup and numerical timings are reported separately.");
        end
        function startSharedWorker(obj,options)
            session=options.session;
            assert(isa(session,'mdemat.application.experiment.WorkerSession')&&isscalar(session)&&isvalid(session), ...
                'mdemat:experiment:WorkerSession','Supply a living GUI-owned WorkerSession.');
            session.poll();reused=session.IsRunning;
            cold=~reused||~isfinite(session.PID)||session.PID<=0;
            obj.WorkerLease=runLease('acquire');
            request=struct('Id',obj.Definition.Id,'Parameters',obj.Parameters,'Configuration',obj.OptionResolution, ...
                'SourceStamp',obj.ExpectedSourceStamp,'ParentPID',feature('getpid'), ...
                'WorkerThreads',options.workerThreads,'WorkingDirectory',string(pwd), ...
                'LiveVisualization',options.liveVisualization,'MaxPlotPoints',options.maxPlotPoints, ...
                'VisualizationInterval',options.visualizationInterval, ...
                'VisualizationFraction',options.visualizationFraction, ...
                'VisualizationMode',options.visualizationMode,'VisualizationTimes',options.visualizationTimes);
            [directory,process]=session.submit(request);
            obj.WorkerSession=session;obj.WorkerProcess=process;
            [~,identifier]=fileparts(directory);obj.SharedJobId=string(identifier);
            obj.WorkerInfo=emptyWorkerInfo();obj.WorkerInfo.Isolated=true;
            obj.WorkerInfo.Persistent=true;obj.WorkerInfo.Directory=string(directory);
            obj.WorkerInfo.SessionDirectory=session.Directory;obj.WorkerInfo.RecoveryDirectory=session.RecoveryDirectory;
            obj.WorkerInfo.PID=session.PID;obj.WorkerInfo.RequestedThreads=options.workerThreads;
            obj.WorkerInfo.ProcessReused=reused;obj.WorkerInfo.ColdStartup=cold;
            obj.WorkerInfo.StartedUTC=string(datetime('now',TimeZone='UTC'));
            obj.State="RUNNING";obj.Clock=tic;
            phase="WorkerQueued";if cold,phase="WorkerStartup";end
            obj.Progress=struct('Phase',phase,'Status','RUNNING','AcceptedStep',0, ...
                'Time',[],'CompletedCases',0,'RequestedCases',0,'ElapsedSeconds',0);
            if options.autoPoll,obj.startWorkerTimer();end
            obj.publish("Reusable numerical MATLAB session submitted; the GUI owns its live graphics.");
        end
        function startWorkerTimer(obj)
            obj.WorkerTimer=timer('ExecutionMode','fixedSpacing','Period',.25,'BusyMode','drop', ...
                'Name','MdeMat worker polling','TimerFcn',@(~,~)obj.pollWorker());
            start(obj.WorkerTimer);
        end
        function pollFrame(obj,directory)
            file=fullfile(directory,'frame.mat');if ~isfile(file),return;end
            try
                data=load(file,'message');frame=data.message;
                assert(isstruct(frame)&&isscalar(frame)&& ...
                    all(isfield(frame,{'Schema','Version','Sequence','GeometryId','Data'}))&& ...
                    string(frame.Schema)=="MdeMat.resultFrame"&&string(frame.Version)=="1.0.0"&& ...
                    mdemat.utils.base.isPlainValue(frame), ...
                    'mdemat:experiment:WorkerFrame','Invalid accepted numeric frame.');
                if frame.Sequence<=obj.FrameSequence,return;end
                expected=obj.ExpectedSourceStamp;
                if strlength(expected)==0,expected=obj.FrameSourceStamp;end
                assert(isfield(frame,'SourceStamp')&&isscalar(string(frame.SourceStamp))&& ...
                    ~isempty(regexp(char(frame.SourceStamp),'^[a-f0-9]{64}$','once'))&& ...
                    (strlength(expected)==0||string(frame.SourceStamp)==expected), ...
                    'mdemat:experiment:WorkerFrameSource','The frame belongs to another reviewed source identity.');
                if isfield(frame,'AvailableViews')
                    views=frame.AvailableViews;
                    assert(isstruct(views)&&all(isfield(views,{'Id','Title','Kind','Note'})), ...
                        'mdemat:experiment:WorkerFrameViews','Physical view descriptions are incomplete.');
                    obj.LiveViews=views;
                end
                assert(isfield(frame,'SelectionSequence')&&isnumeric(frame.SelectionSequence)&& ...
                    isscalar(frame.SelectionSequence)&&isfinite(frame.SelectionSequence)&& ...
                    frame.SelectionSequence>=0&&frame.SelectionSequence==fix(frame.SelectionSequence), ...
                    'mdemat:experiment:WorkerFrameSelection','A frame requires its view request identity.');
                if frame.SelectionSequence<obj.ViewRequestSequence|| ...
                        strlength(obj.RequestedViewId)>0&&string(frame.ViewId)~=obj.RequestedViewId
                    return;
                end
                if isempty(fieldnames(obj.FrameGeometry))||string(obj.FrameGeometry.GeometryId)~=string(frame.GeometryId)
                    data=load(fullfile(directory,'geometry.mat'),'message');geometry=data.message;
                    if string(geometry.GeometryId)~=string(frame.GeometryId),return;end
                    obj.FrameGeometry=geometry;
                end
                if isstruct(frame.Data.Samples)&&~isempty(frame.Data.Samples)
                    geometry=obj.FrameGeometry.Data.Samples;
                    geometry.Values=frame.Data.Samples.Values;frame.Data.Samples=geometry;
                end
                obj.LatestFrame=frame;obj.FrameSequence=double(frame.Sequence);obj.FrameError="";
                obj.FrameSourceStamp=string(frame.SourceStamp);
            catch failure
                entry=string(failure.identifier)+": "+string(failure.message);
                obj.FrameError=entry;
                if isempty(obj.ObservationErrors)||obj.ObservationErrors(end)~=entry
                    obj.ObservationErrors(end+1,1)=entry;
                    if numel(obj.ObservationErrors)>50,obj.ObservationErrors=obj.ObservationErrors(end-49:end);end
                end
            end
        end
        function pollCapturedFrames(obj,directory)
            if obj.QueuedVisualizationMode~="timeNodes",return;end
            file=fullfile(directory,'captures.mat');info=dir(file);if isempty(info),return;end
            signature=[info.datenum,info.bytes];if isequal(signature,obj.CaptureIndexSignature),return;end
            try
                data=load(file,'message');record=data.message;
                assert(isstruct(record)&&isscalar(record)&& ...
                    all(isfield(record,{'Schema','Version','SourceStamp','Count','Report'}))&& ...
                    string(record.Schema)=="MdeMat.capturedFrames"&&string(record.Version)=="1.0.0"&& ...
                    mdemat.utils.base.isPlainValue(record), ...
                    'mdemat:experiment:CaptureProtocol','Invalid captured-frame index.');
                validateattributes(record.Count,{'double'},{'scalar','integer','finite','nonnegative','<=',512});
                expected=obj.ExpectedSourceStamp;if strlength(expected)==0,expected=obj.FrameSourceStamp;end
                assert(~isempty(regexp(char(record.SourceStamp),'^[a-f0-9]{64}$','once'))&& ...
                    (strlength(expected)==0||string(record.SourceStamp)==expected), ...
                    'mdemat:experiment:CaptureSource','Captured frames belong to another source identity.');
                frames=obj.CapturedFrames;
                for index=numel(frames)+1:record.Count
                    packet=load(fullfile(directory,sprintf('capture-%04d.mat',index)),'message');
                    frames{index,1}=packet.message;
                end
                obj.acceptCapturedFrames(frames,record.Report,string(record.SourceStamp),true);
                obj.CaptureIndexSignature=signature;obj.FrameSourceStamp=string(record.SourceStamp);
            catch failure
                obj.FrameError=string(failure.identifier)+": "+string(failure.message);
                if ~ismember(obj.FrameError,obj.ObservationErrors),obj.ObservationErrors(end+1)=obj.FrameError;end
            end
        end
        function acceptCapturedFrames(obj,frames,report,stamp,incremental)
            if nargin<5,incremental=false;end
            assert(iscell(frames)&&numel(frames)<=512&&isstruct(report)&&isscalar(report)&& ...
                all(isfield(report,{'CapturedFrameCount','RetainedBytes','RetentionLimitReached','Records'}))&& ...
                report.CapturedFrameCount==numel(frames)&&report.RetainedBytes<=128*1024^2&& ...
                mdemat.utils.base.isPlainValue(report), ...
                'mdemat:experiment:CaptureProtocol','Invalid bounded frame-retention report.');
            bytes=0;first=1;
            if incremental,first=numel(obj.CapturedFrames)+1;bytes=obj.CapturedFrameBytes;end
            for index=first:numel(frames)
                frame=frames{index};
                assert(isstruct(frame)&&isscalar(frame)&& ...
                    all(isfield(frame,{'Schema','Version','Data','SourceStamp','Capture'}))&& ...
                    string(frame.Schema)=="MdeMat.resultFrame"&&string(frame.Version)=="1.0.0"&& ...
                    string(frame.SourceStamp)==stamp&&mdemat.utils.base.isPlainValue(frame), ...
                    'mdemat:experiment:CaptureProtocol','Invalid saved physical frame.');
                validateCapturedTime(frame.Data.Time,frame.Capture);
                storage=whos('frame');bytes=bytes+storage.bytes;
            end
            assert(bytes<=128*1024^2,'mdemat:experiment:CaptureMemoryLimit', ...
                'Imported saved frames exceed the 128 MiB packet-storage limit.');
            obj.CapturedFrames=reshape(frames,[],1);obj.FrameCaptureReport=report;obj.CapturedFrameBytes=bytes;
        end
        function importWorkerTerminal(obj,message)
            required={'State','Result','PartialResult','ObservationReport','Error','Progress','Log','ObservationErrors','ElapsedSeconds','HasFigures'};
            assert(all(isfield(message,required))&&ismember(string(message.State), ...
                ["COMPLETED","PARTIAL","CANCELLED","FAILED"]), ...
                'mdemat:experiment:WorkerProtocol','Incomplete worker terminal record.');
            if strlength(obj.FrameSourceStamp)>0
                assert(isfield(message.ObservationReport,'SourceIdentity')&& ...
                    isfield(message.ObservationReport.SourceIdentity,'StartStamp')&& ...
                    string(message.ObservationReport.SourceIdentity.StartStamp)==obj.FrameSourceStamp, ...
                    'mdemat:experiment:WorkerFrameSource','The accepted result and its live frame have different source identities.');
            end
            importClock=tic;result=[];partial=[];
            if ~isempty(message.Result),result=mdemat.application.experiment.restorePortableResult(message.Result);validateResult(result);end
            if ~isempty(message.PartialResult),partial=mdemat.application.experiment.restorePortableResult(message.PartialResult);validateResult(partial);end
            assert(message.State~="COMPLETED"||~isempty(result),'mdemat:experiment:WorkerProtocol','Completed worker did not return its accepted result.');
            retained=result;if isempty(retained),retained=partial;end
            if ~isempty(retained)&&isfield(retained.Details,'DisplayFrames')&& ...
                    isfield(retained.Details,'FrameCaptureReport')
                stamp="";
                if isfield(message.ObservationReport,'SourceIdentity'),stamp=string(message.ObservationReport.SourceIdentity.StartStamp);end
                obj.acceptCapturedFrames(retained.Details.DisplayFrames,retained.Details.FrameCaptureReport,stamp);
            elseif isfield(message,'FrameCaptureReport')
                obj.FrameCaptureReport=message.FrameCaptureReport;
            end
            obj.Result=result;obj.PartialResult=partial;
            if message.State=="COMPLETED",obj.LastSuccessfulResult=result;end
            obj.ObservationReport=message.ObservationReport;obj.Error=message.Error;
            if message.State=="COMPLETED"
                obj.LastSuccessfulReport=mdemat.application.experiment.scientificReport(result, ...
                    observation=message.ObservationReport);
            end
            if isfield(message,'FrameError'),obj.FrameError=string(message.FrameError);end
            obj.Progress=message.Progress;obj.Log=message.Log;obj.ObservationErrors=message.ObservationErrors;
            wall=toc(obj.Clock);
            obj.WorkerInfo.HasFigures=logical(message.HasFigures);obj.WorkerInfo.ResultConsumed=true;
            if isfield(message,'PID')
                validateattributes(message.PID,{'numeric'},{'scalar','real','finite','positive','integer'});
                obj.WorkerInfo.PID=double(message.PID);
            end
            if isfield(message,'ComputationThreads'),obj.WorkerInfo.ThreadLimit=message.ComputationThreads;end
            obj.ObservationReport.Worker=struct('Isolated',true,'PID',obj.WorkerInfo.PID, ...
                'RequestedComputationThreads',obj.WorkerInfo.RequestedThreads,'ComputationThreads',obj.WorkerInfo.ThreadLimit, ...
                'WallSeconds',wall,'OwnerRunSeconds',message.ElapsedSeconds, ...
                'ResultImportSeconds',toc(importClock), ...
                'StartupAndTransportRemainderSeconds',max(0,wall-message.ElapsedSeconds), ...
                'TimingScope','Wall includes child startup, preparation, numerical work and IPC; owner time includes numerical execution and final source verification. The remainder is not an isolated IPC benchmark.', ...
                'AcceptedResultInspectionOnly',true,'ResumeSupported',false, ...
                'FiguresInIndependentProcess',obj.WorkerInfo.HasFigures, ...
                'MemoryScope','Memory samples belong to the numerical MATLAB worker, not the desktop process.');
            obj.ObservationReport.Worker.Persistent=obj.WorkerInfo.Persistent;
            obj.ObservationReport.Worker.ProcessReused=obj.WorkerInfo.ProcessReused;
            obj.ObservationReport.Worker.ColdStartup=obj.WorkerInfo.ColdStartup;
            obj.ObservationReport.Worker.SessionDirectory=obj.WorkerInfo.SessionDirectory;
            obj.ObservationReport.Worker.RecoveryDirectory=obj.WorkerInfo.RecoveryDirectory;
            if isfield(message,'WorkingDirectory'),obj.ObservationReport.Worker.WorkingDirectory=message.WorkingDirectory;end
            if isfield(message,'ParentPIDInspectionAvailable'),obj.ObservationReport.Worker.ParentPIDInspectionAvailable=message.ParentPIDInspectionAvailable;end
            if isfield(message,'WorkerStopReason'),obj.ObservationReport.Worker.StopSignalReason=message.WorkerStopReason;end
            if isfield(message,'SerializationSeconds'),obj.ObservationReport.Worker.SerializationSeconds=message.SerializationSeconds;end
            if isfield(message,'WorkerBodySeconds'),obj.ObservationReport.Worker.WorkerBodySeconds=message.WorkerBodySeconds;end
            obj.ObservationReport.Worker.TimingScope= ...
                'Worker body includes preparation, numerical work, observation and terminal preparation. Serialization includes portable-value encoding and terminal metadata/figure preparation, excluding final MAT disk transfer. Parent import measures exact result restoration/validation after the terminal MAT load. These are wall times, not pure IPC costs.';
            if ~isempty(obj.PartialResult)&&isfield(obj.PartialResult.Report,'ObservationReport')
                obj.PartialResult.Report.ObservationReport=obj.ObservationReport;
            end
            obj.writeWorkerSignal('consumed.request',struct('Consumed',true));
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession),obj.WorkerSession.consumed(obj.SharedJobId);end
            obj.releaseWorkerTimer();obj.WorkerLease=[];
            obj.Duration=wall;obj.Clock=[];obj.State=string(message.State);
            obj.publish("Independent worker finished: "+obj.State);
        end
        function failWorker(obj,identifier,message)
            obj.writeWorkerSignal('stop.mat',struct('SourceChanged',false,'Paths',strings(0,1),'Reason',"TransportFailure"));
            obj.writeWorkerSignal('abandon.request',struct('Requested',true));
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession),obj.WorkerSession.abandon(obj.SharedJobId);end
            if isempty(fieldnames(obj.ObservationReport))
                control=mdemat.common.execution.RunControl();
                obj.ObservationReport=control.finish('FAILED',obj.configuration());
            end
            obj.ObservationReport.Worker=struct('Isolated',true,'PID',obj.WorkerInfo.PID, ...
                'ExitCode',obj.WorkerInfo.ExitCode,'Log',obj.workerLogTail(), ...
                'Scope','No accepted result is invented when a worker or its transport fails.');
            obj.releaseWorkerTimer();obj.WorkerLease=[];
            if ~isempty(obj.WorkerProcess)&&~obj.WorkerProcess.isAlive(),obj.releaseWorker();end
            obj.recordFailure(MException(identifier,'%s',message));
        end
        function text=workerLogTail(obj)
            text="";
            for name=["worker.log","native.log","native-error.log","launcher-error.log"]
                file=fullfile(obj.WorkerInfo.Directory,name);
                if ~isfile(file),continue;end
                stream=fopen(file,'rb');if stream<0,continue;end
                guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
                fseek(stream,max(0,dir(file).bytes-16384),'bof');
                value=native2unicode(reshape(fread(stream,Inf,'*uint8'),1,[]),'UTF-8');
                text=text+newline+string(value);clear guard
            end
        end
        function writeWorkerSignal(obj,name,message)
            if ~obj.WorkerInfo.Isolated||~isfolder(obj.WorkerInfo.Directory),return;end
            try,writeWorkerMessage(fullfile(obj.WorkerInfo.Directory,name),message);
            catch failure
                obj.ObservationErrors(end+1,1)="Worker signal "+name+": "+string(failure.message);
            end
        end
        function releaseWorkerTimer(obj)
            value=obj.WorkerTimer;obj.WorkerTimer=[];
            if ~isempty(value)&&isvalid(value),stop(value);delete(value);end
        end
        function endWorkerPoll(obj)
            if isvalid(obj),obj.WorkerPolling=false;end
        end
        function releaseWorker(obj)
            obj.releaseWorkerTimer();obj.WorkerLease=[];
            if ~isempty(obj.WorkerProcess)&&~obj.WorkerProcess.isAlive()&&obj.WorkerInfo.Isolated
                directory=char(obj.WorkerInfo.Directory);
                if isfolder(directory)&&isempty(obj.WorkerSession)
                    try,rmdir(directory,'s');catch,end
                end
            end
            % A completed worker with user-owned figures deliberately keeps
            % its process. It cleans its own directory when those close.
            obj.WorkerProcess=[];obj.WorkerSession=[];obj.SharedJobId="";
        end
        function runQueued(obj)
            if obj.State~="QUEUED",return;end
            % The single-shot timer must finish its own dispatch before its
            % StopFcn deletes it. Deleting it from run() invalidates MATLAB's
            % internal callback source while that callback is still active.
            obj.QueueTimer=[];
            obj.run(throwOnFailure=false,maxPlotPoints=obj.QueuedMaxPlotPoints, ...
                visualizationMode=obj.QueuedVisualizationMode,visualizationTimes=obj.QueuedVisualizationTimes);
        end
        function candidate=invoke(obj)
            % Re-resolve the trusted catalog immediately before execution;
            % caller-supplied AbsolutePath or Name fields are never executed.
            request=mdemat.application.experiment.validateRequest(obj.Definition.Id,obj.Parameters);
            verifyOptionsBinding(request.Configuration,obj.OptionResolution);
            definition=request.Definition;obj.Definition=definition;
            % Freeze the reviewed file patch as ordinary named options. It
            % retains the same explicit override set, and the
            % entry never reloads a mutable external file during mathematics.
            parameters=obj.OptionResolution.FileValues;
            for key=fieldnames(obj.Parameters).',parameters.(key{1})=obj.Parameters.(key{1});end
            if isfield(obj.EffectiveParameters,'configFile'),parameters.configFile="";end
            if obj.SuppressNativePlot&&isfield(obj.EffectiveParameters,'plot'),parameters.plot=false;end
            if ~definition.Available
                error('mdemat:experiment:Unavailable','%s',definition.UnavailableReason);
            end
            source=char(definition.AbsolutePath);folder=fileparts(source);
            examplesRoot=fullfile(mdemat.utils.environment.toolboxRoot(),'examples');
            if isfolder(examplesRoot),addpath(examplesRoot,'-begin');end
            addpath(folder,'-begin');
            resolved=which(char(definition.Name));
            if ~samePath(resolved,source)
                error('mdemat:experiment:ShadowedEntry','The selected example resolves outside its catalog source: %s.',definition.Name);
            end
            % An empty public runtime patch creates no monitor in common
            % execution. Enable a quiet real monitor where the entry declares
            % that capability; the scoped listener remains independent.
            if any(string({definition.Parameters.Name})=="runtime") && ...
                    isstruct(obj.EffectiveParameters.runtime)&&isempty(fieldnames(obj.EffectiveParameters.runtime))&& ...
                    (~isfield(parameters,'runtime')||isempty(fieldnames(parameters.runtime)))
                parameters.runtime=struct('Level',0,'UpdateInterval',0.25);
            end
            factory=str2func(char(definition.Name));
            binding=functions(factory);
            if ~isfield(binding,'file')||~samePath(binding.file,source)
                error('mdemat:experiment:ShadowedEntry','The example handle is not bound to its catalog source.');
            end
            if definition.Id=="mergePlasmaResults"
                inputDir=obj.EffectiveParameters.inputDir;outputDir=obj.EffectiveParameters.outputDir;
                groupBy=obj.EffectiveParameters.groupBy;
                parameters=rmfield(parameters,intersect(fieldnames(parameters),{'inputDir','outputDir','groupBy'}));
                args=namedargs2cell(parameters);factory(inputDir,outputDir,groupBy,args{:});
                candidate=mdemat.common.execution.exampleResult("postprocess","mergePlasmaResults","notApplicable", ...
                    report=struct('Status','COMPLETED','Meaning','File merge; no numerical solution'), ...
                    details=struct('InputDirectory',inputDir,'OutputDirectory',outputDir,'GroupBy',groupBy));
            else
                args=namedargs2cell(parameters);candidate=factory(args{:});
            end
            candidate=obj.attachOptionsRecord(candidate);
        end
        function value=attachOptionsRecord(obj,value)
            if ~isstruct(value)||~isscalar(value),return;end
            record=obj.OptionResolution;
            if isfield(value,'Details')&&isfield(value.Details,'Options')&& ...
                    isstruct(value.Details.Options)&&isfield(value.Details.Options,'Effective')
                actual=value.Details.Options;record.Effective=actual.Effective;
                if isfield(record.Effective,'configFile'),record.Effective.configFile=record.File;end

            end
            if ~isfield(value,'Details'),value.Details=struct();end
            value.Details.Options=record;
        end
        function observe(obj,value)
            if ~isempty(obj.RuntimeControl),value.Memory=obj.RuntimeControl.memoryObservation();end
            obj.Progress=value;
            % A tracker reports an already committed numerical step before
            % RunControl publishes its actual accepted-value boundary. Its
            % first notice must not consume that boundary's mandatory notice.
            firstAccepted=isfield(value,'AcceptedStep')&&value.AcceptedStep>0&&obj.AwaitFirstProgress;
            if firstAccepted,obj.AwaitFirstProgress=false;end
            terminal=isfield(value,'Status')&&~strcmp(value.Status,'RUNNING');
            obj.publishProgress(firstAccepted||terminal||obj.CancelRequested);
        end
        function observeBoundary(obj,event)
            if isempty(obj.RuntimeControl),return;end
            value=obj.Progress;
            if isempty(fieldnames(value)),value=struct('Phase','Numerics','Status','RUNNING');end
            value.AcceptedStep=obj.RuntimeControl.AcceptedSteps;value.Time=obj.RuntimeControl.Time;
            value.CompletedCases=obj.RuntimeControl.CompletedCases;value.RequestedCases=obj.RuntimeControl.RequestedCases;
            value.Memory=obj.RuntimeControl.memoryObservation();
            value.Boundary=event;value.ElapsedSeconds=obj.ElapsedSeconds;obj.Progress=value;
            kind=string(event.Kind);
            initial=kind=="prepared"&&obj.CapturePolicy.Mode=="timeNodes"&& ...
                isfield(obj.RuntimeControl.Visualization,'InterpolationPolicy')&& ...
                string(obj.RuntimeControl.Visualization.InterpolationPolicy)=="linearSamples";
            if initial||ismember(kind,["accepted","sampled","solved","case"])
                if obj.LocalFrameCapture,obj.captureLocalFrame(event);end
                if obj.NotifyAcceptedFrames
                    try
                        notify(obj,'AcceptedBoundary');
                    catch failure
                        obj.ObservationErrors(end+1)=string(failure.identifier)+": "+string(failure.message);
                    end
                end
            end
            if kind=="prepared",obj.AwaitFirstProgress=true;obj.AwaitFirstAccepted=true;end
            if kind=="sampled"
                % Raw accepted boundaries retain immediate stop semantics.
                % Physical recovery follows later and has its own paced
                % notice so raw progress cannot starve the actual field.
                if isempty(obj.LastSampleNotice)||toc(obj.LastSampleNotice)>=0.125||obj.CancelRequested
                    obj.publishProgress(true);obj.LastSampleNotice=tic;
                end
                return;
            end
            firstAccepted=kind=="accepted"&&obj.AwaitFirstAccepted;
            if firstAccepted,obj.AwaitFirstAccepted=false;end
            obj.publishProgress(firstAccepted||ismember(kind,["prepared","case","solved"])||obj.CancelRequested);
        end
        function captureLocalFrame(obj,event)
            prepared=string(event.Kind)=="prepared";time=obj.RuntimeControl.Time;
            if prepared,time=event.Time;end
            interpolation="";
            if isfield(obj.RuntimeControl.Visualization,'InterpolationPolicy')
                interpolation=string(obj.RuntimeControl.Visualization.InterpolationPolicy);
            end
            [obj.CapturePolicy,request]=frameCaptureRequest(obj.CapturePolicy,time,event);
            obj.FrameCaptureReport=frameCaptureReport(obj.CapturePolicy);
            support=interpolation=="linearSamples"&& ...
                ismember(string(event.Kind),["prepared","accepted","sampled"])&& ...
                obj.CapturePolicy.NextNode<=numel(obj.CapturePolicy.RequestedTimes)&& ...
                ~obj.CapturePolicy.RetentionLimitReached;
            if isempty(request)&&~support,return;end
            try
                value=mdemat.application.experiment.acceptedResult(obj,prepared=prepared);
                if isempty(value),return;end
                [views,index]=physicalFrameViews(value,obj.Definition,"");
                if isempty(index),return;end
                sequence=obj.FrameSequence+1;
                frame=mdemat.application.experiment.captureReferenceFrame(value,views(index), ...
                    maxPoints=obj.CapturePointBudget,sequence=sequence,previous=obj.FrameGeometry);
                frame.SourceStamp=obj.SourceStamp;frame.SelectionSequence=0;
                [obj.CapturePolicy,frames]=captureNodeFrames(obj.CapturePolicy,frame,request,value,views(index),interpolation);
                obj.FrameCaptureReport=frameCaptureReport(obj.CapturePolicy);
                obj.FrameGeometry=frame;
                if ~isempty(frames)
                    obj.CapturedFrames=obj.CapturePolicy.Frames;obj.LatestFrame=frames{end};
                    obj.FrameSequence=frames{end}.Sequence;obj.FrameError="";
                elseif obj.CapturePolicy.RetentionLimitReached
                    obj.FrameError=obj.CapturePolicy.RetentionError;
                    if ~ismember(obj.FrameError,obj.ObservationErrors),obj.ObservationErrors(end+1)=obj.FrameError;end
                end
            catch failure
                obj.FrameError=string(failure.identifier)+": "+string(failure.message);
                if ~ismember(obj.FrameError,obj.ObservationErrors),obj.ObservationErrors(end+1)=obj.FrameError;end
            end
        end
        function result=attachCapturedFrames(obj,result)
            if isempty(result),return;end
            result=obj.attachOptionsRecord(result);
            if ~obj.LocalFrameCapture,return;end
            obj.FrameCaptureReport=frameCaptureReport(obj.CapturePolicy);
            result.Details.DisplayFrames=obj.CapturedFrames;
            result.Details.FrameCaptureReport=obj.FrameCaptureReport;
        end
        function publishProgress(obj,force)
            % Accepted data always update; only expensive GUI notifications
            % are paced. The first accepted point remains immediately usable
            % as a cooperative stop boundary, including short simulations.
            if force||isempty(obj.LastProgressNotice)||toc(obj.LastProgressNotice)>=0.125
                obj.publish("");obj.LastProgressNotice=tic;
            end
        end
        function value=configuration(obj)
            defaults=struct();
            for parameter=reshape(obj.Definition.Parameters,1,[])
                defaults.(parameter.Name)=parameter.Default;
            end
            value=struct('Id',obj.Definition.Id,'Version','1.0.0','Parameters',obj.Parameters, ...
                'DeclaredDefaults',defaults,'EffectiveParameters',obj.EffectiveParameters, ...
                'Options',obj.OptionResolution,'Source',obj.Definition.RelativePath);
            if isfield(obj.SourceIdentity,'Stamp'),value.SourceStamp=obj.SourceIdentity.Stamp;end
        end
        function attachSourceReport(obj)
            if ~isfield(obj.SourceIdentity,'Stamp'),return;end
            clock=tic;
            try
                [~,current]=mdemat.application.experiment.refreshExampleCatalog(obj.SourceIdentity,force=true);
            catch failure
                obj.ObservationReport.SourceIdentity=struct('StartStamp',obj.SourceIdentity.Stamp, ...
                    'EndStamp',"unavailable",'Consistent',false,'ChangedFiles',obj.DetectedSourceChanges, ...
                    'ChangeReason',obj.SourceChangeReason, ...
                    'PreparationSeconds',obj.SourcePreparationSeconds,'VerificationSeconds',toc(clock), ...
                    'Diagnostic',string(failure.identifier)+" "+string(failure.message));
                return;
            end
            changed=unique([obj.DetectedSourceChanges(:);current.SourceChanges(:)]);
            obj.ObservationReport.SourceIdentity=struct('StartStamp',obj.SourceIdentity.Stamp, ...
                'EndStamp',current.Stamp,'Consistent',~current.Changed&&isempty(changed)&&~current.RequiresNewSession&&~obj.SourceInterruption,'ChangedFiles',changed, ...
                'ChangeReason',obj.SourceChangeReason, ...
                'PreparationSeconds',obj.SourcePreparationSeconds,'VerificationSeconds',toc(clock), ...
                'ClearedEntrypoints',obj.SourceIdentity.ClearedEntrypoints, ...
                'LoadedDefinitionChanges',current.LoadedDefinitionChanges, ...
                'BaselineLoadedDefinitions',current.BaselineLoadedDefinitions, ...
                'LoadedIdentityScope',current.LoadedIdentityScope, ...
                'ReviewedSourceStamp',obj.ExpectedSourceStamp, ...
                'Scope','Saved source identity during this invocation; loaded-definition changes are tracked since the session first observed these sources.', ...
                'Policy','No hot replacement is requested. Source edits are recorded; use an independent MATLAB session for changed loaded classes.');
        end
        function value=makePartial(obj,control,maxPoints)
            snapshot=control.Snapshot;payload=[];
            if isfield(snapshot,'Value'),payload=snapshot.Value;end
            meshType="notApplicable";
            if isfield(obj.Parameters,'meshType'),meshType=string(obj.Parameters.meshType);
            elseif ~isempty(obj.Definition.MeshTypes),meshType=string(obj.Definition.MeshTypes(1));end
            state=[];solution=payload;tables=control.Tables;visualization=control.Visualization;
            % Execution-only reference suppliers may close over Scheme and
            % its caches. Retained results contain sampled plain references,
            % never that live provider or its last-frame working record.
            internal=intersect(fieldnames(visualization),{'ReferenceSampler','LastReference'});
            if ~isempty(internal),visualization=rmfield(visualization,internal);end
            details=struct('Partial',true,'AcceptedBoundary',control.Boundary, ...
                'RequestedConfiguration',obj.configuration(),'AcceptedReport',snapshot.Report);
            details.StateAvailable=snapshot.Available;details.StateUnavailableReason=snapshot.UnavailableReason;
            if isstruct(payload)&&isscalar(payload)&&all(isfield(payload,{'Version','Problem','Experiment','Tables','Solution','State'}))
                state=payload.State;solution=payload.Solution;
                keys=fieldnames(payload.Tables);for k=1:numel(keys),tables.(keys{k})=payload.Tables.(keys{k});end
                details.CompletedEntry=payload.Details;
                if isempty(fieldnames(visualization)),visualization=payload.Visualization;end
            elseif isa(payload,'mdemat.custom.execution.State')
                state=payload;solution=[];
            end
            report=struct('Status','PARTIAL','Reason',obj.ObservationReport.Reason, ...
                'ScientificStatus','Incomplete experiment; only available accepted values and completed cases are retained. StateAvailable describes whether numerical state values remain valid.', ...
                'ObservationReport',obj.ObservationReport);
            value=mdemat.common.execution.exampleResult(string(obj.Definition.Family), ...
                string(obj.Definition.Id),meshType,state=state,solution=solution,tables=tables, ...
                report=report,visualization=visualization,details=details);
            value=mdemat.application.experiment.captureReferenceResult(value,maxPoints=maxPoints);
        end
        function recordFailure(obj,failure)
            if isempty(fieldnames(obj.ObservationReport))
                control=mdemat.common.execution.RunControl();
                obj.ObservationReport=control.finish('FAILED',obj.configuration());
                obj.ObservationReport.Reason=failure.identifier;
            end
            obj.Error=struct('Identifier',failure.identifier,'Message',failure.message, ...
                'Stack',failure.stack,'Report',getReport(failure,'extended','hyperlinks','off'));
            obj.Result=[];
            obj.finish("FAILED",string(failure.identifier)+": "+string(failure.message));
        end
        function finish(obj,state,message)
            if ~isempty(obj.Clock),obj.Duration=toc(obj.Clock);end
            obj.Clock=[];obj.State=state;obj.publish(message);
        end
        function publish(obj,message)
            if strlength(message)>0
                obj.Log(end+1)=message;
                if numel(obj.Log)>500,obj.Log=obj.Log(end-499:end);end
            end
            try
                notify(obj,'Changed');
                drawnow limitrate
            catch failure
                obj.ObservationErrors(end+1)=string(failure.identifier)+": "+string(failure.message);
            end
        end
        function releaseTimer(obj)
            value=obj.QueueTimer;obj.QueueTimer=[];
            if ~isempty(value)&&isvalid(value)
                stop(value);if isvalid(value),delete(value);end
            end
        end
    end
end

function restoreEnvironment(previousPath,previousDirectory)
path(previousPath);
if isfolder(previousDirectory),cd(previousDirectory);end
end
function yes=samePath(a,b)
a=replace(string(a),'\','/');b=replace(string(b),'\','/');
if ispc,yes=strcmpi(a,b);else,yes=strcmp(a,b);end
end
function validateResult(value)
required={'Version','Problem','Experiment','MeshType','State','Solution','Tables', ...
    'Report','Manifest','Visualization','Details'};
if ~isstruct(value)||~isscalar(value)||~all(isfield(value,required))|| ...
        ~strcmp(value.Version,'1.0.0')||~isstruct(value.Tables)||~isscalar(value.Tables)
    error('mdemat:experiment:ResultContract','The example did not return the standard 1.0.0 result.');
end
for name=fieldnames(value.Tables).'
    if ~istable(value.Tables.(name{1}))
        error('mdemat:experiment:ResultContract','Result tables must contain named MATLAB tables.');
    end
end
end

function lease=runLease(operation)
persistent active
if isempty(active),active=false;end
lease=[];
if strcmp(operation,'release'),active=false;return;end
if active
    error('mdemat:experiment:ProcessBusy', ...
        'Another MdeMat experiment is executing in this MATLAB process.');
end
lease=onCleanup(@()runLease('release'));active=true;
end

function value=emptyWorkerInfo()
value=struct('Isolated',false,'Directory',"",'PID',NaN,'StartedUTC',"", ...
    'HasFigures',false,'ExitCode',NaN,'ResultConsumed',false,'RequestedThreads',NaN,'ThreadLimit',NaN, ...
    'Persistent',false,'SessionDirectory',"",'RecoveryDirectory',"", ...
    'ProcessReused',false,'ColdStartup',false);
end
