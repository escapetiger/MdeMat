classdef ExperimentApp < handle
    %EXPERIMENTAPP Two-page scientific workbench over the real example APIs.
    % The window owns UI resources only. Numerical accepted states, caches
    % and method stages remain with their original algorithm objects.
    properties (SetAccess=private)
        Figure
        Controls = struct()
        Catalog
        Controller
        SelectedId = ""
        SelectedProblemId (1,1) string = ""
        SelectedDimension (1,1) double = NaN
        SelectedStudyKind (1,1) string = ""
        Page (1,1) string = "selection"
        BrowsingFamily (1,1) string = ""
        SourceStatus (1,1) struct = struct()
        InterfaceErrors = struct('Identifier',{},'Message',{},'Report',{})
        Theme (1,1) struct = struct()
        InterfaceStatistics (1,1) struct = struct('Updates',0,'ProgressEvents',0, ...
            'ReportNodes',0,'FullReportPreviews',0,'SourceChecks',0, ...
            'SourceUnchangedSkips',0,'TablePreviews',0,'Presentations',0, ...
            'RequestedFramesPresented',0,'LivePlotUpdates',0,'LivePlotErrors',0,'LivePlotSeconds',0,'LatestQuietSeconds',.1, ...
            'LiveFramesCoalesced',0,'LiveFramesPerSecond',0,'WorkerPrewarms',0)
    end
    properties (Access=private)
        Subscription
        Closing = false
        Refreshing = false
        RenderedState = ""
        TreeCount = 0
        ServiceTimer = []
        ServiceBusy = false
        LastSourceProbe = []
        SourceProbeInterval (1,1) double = 2
        FullSourceProbeInterval (1,1) double = 30
        LastFullSourceProbe = []
        SourceWatch = []
        SourceWatchDirectoryCount (1,1) double = 0
        SourceWatchResetNeeded (1,1) logical = false
        SourceWatchFailure (1,1) string = ""
        WorkerSession = []
        WarmupPending (1,1) logical = false
        LastWorkerProbe = []
        LastProgressRefresh = []
        ParameterEditor = []
        PresentedCaptureCount (1,1) double = 0
        ReplayPlaying (1,1) logical = true
        ManualReplay (1,1) logical = false
        EffectiveOptions (1,1) struct = struct()
        ConfigurationInfo (1,1) struct = struct()
        ConfigurationFileStat double = []
        SettingsGroup (1,1) string = "general"
        LivePlot = []
        LiveFrameSequence (1,1) double = 0
        LivePlotDismissed = false
        LivePlotError (1,1) string = ""
        LivePlotClock = []
        LivePlotQuiet (1,1) double = .1
        LivePlotPacing (1,1) struct = struct()
        LiveRateClock = []
        LiveRateUpdates (1,1) double = 0
        LivePlotEpoch (1,1) double = 0
        TableCache (1,1) struct = struct()
        ResultRevision (1,1) double = 0
        RenderedResultKey (1,1) string = ""
        RenderedCapturedCount (1,1) double = -1
        SourceRefreshing = false
        SessionRequired = false
        ParameterConflict = ""
        PendingDefinition (1,1) struct = struct()
        Presentation = []
        CapabilitiesKey = ""
        LastLog = []
        ReportRecord = struct()
        ReportExpanded = false
    end
    methods
        function obj=ExperimentApp(options)
            arguments
                options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
            end
            obj.Theme=mdemat.application.experiment.workbenchTheme();
            [obj.Catalog,obj.SourceStatus]=mdemat.application.experiment.refreshExampleCatalog();
            obj.SessionRequired=obj.SourceStatus.RequiresNewSession;
            try
                obj.buildWindow();
                id="anisotropicEllipticExample";
                if ~any(string({obj.Catalog.Id})==id),id=obj.Catalog(1).Id;end
                obj.selectExample(id);obj.showSelection();
                obj.BrowsingFamily="";obj.Controls.CategoryBody.Visible='off';obj.Controls.Welcome.Visible='on';
                obj.Controls.Enter.Enable='off';
                if obj.SessionRequired,obj.Controls.Source.Text='Loaded class definitions changed. Apply the source in a new session.';end
                obj.Figure.UserData=obj;obj.Figure.Visible=options.visible;
                obj.startServiceTimer();
            catch failure
                delete(obj);rethrow(failure);
            end
        end
        function selectExample(obj,id)
            obj.requireIdle();definition=obj.definition(id);
            obj.adoptExample(definition,definition.DefaultParameters,struct());
        end
        function chooseFamily(obj,family)
            obj.requireIdle();family=string(family);
            entries=obj.browsableCatalog();entries=entries(string({entries.Family})==family);
            if isempty(entries),error('mdemat:experiment:Family','Unknown problem family %s.',family);end
            obj.BrowsingFamily=family;obj.Controls.Family.Value=char(family);obj.Controls.Search.Value='';
            id=obj.SelectedId;if ~ismember(obj.SelectedProblemId,string({entries.Id})),id=entries(1).Id;end
            obj.selectExample(id);
        end
        function selectProblem(obj,id)
            % A problem card preserves its selected real workflow on revisit.
            obj.requireIdle();definition=obj.definition(id);
            assert(definition.BrowserVisible&&definition.Id==definition.CanonicalId, ...
                'mdemat:experiment:Problem','Choose a concrete mathematical problem.');
            if obj.SelectedProblemId==string(id),id=obj.SelectedId;end
            obj.selectExample(id);
        end
        function selectWorkflow(obj,id)
            % Workflow entries keep their own mathematical defaults and APIs.
            obj.requireIdle();definition=obj.definition(id);
            assert(string(definition.CanonicalId)==obj.SelectedProblemId, ...
                'mdemat:experiment:Workflow','Choose a workflow of the selected problem.');
            obj.selectExample(id);
        end
        function selectDimension(obj,dimension)
            %SELECTDIMENSION Choose supported spatial data, never a fake key.
            obj.requireIdle();validateattributes(dimension,{'double'},{'scalar','real','finite','integer','nonnegative'});
            entries=obj.problemEntries();keep=arrayfun(@(entry)ismember(dimension,entry.Dimensions),entries);
            entries=entries(keep);
            assert(~isempty(entries),'mdemat:experiment:Dimension','This equation has no workflow in spatial dimension %d.',dimension);
            matching=arrayfun(@(entry)ismember(obj.SelectedStudyKind,string(entry.StudyKinds)),entries);
            if any(matching),entries=entries(matching);end
            position=find(string({entries.Id})==obj.SelectedId,1);
            if isempty(position),position=1;end
            target=entries(position);current=obj.definition(obj.SelectedId);
            try
                if target.Id==obj.SelectedId
                    if ismember("dimension",string({target.Source.Parameters.Name}))
                        % Preserve incompatible domain/vector edits as a
                        % visible draft; the normal compatibility check blocks Run.
                        obj.ParameterEditor.setValues(struct('dimension',dimension));
                    else
                        obj.SelectedDimension=dimension;obj.refreshWorkflows(current);
                    end
                else
                    % A dimension can require another real recipe. Validate
                    % all existing explicit input before changing selection;
                    % unknown/incompatible physics is never silently dropped.
                    parameters=obj.parameters();
                    if ismember(obj.SelectedStudyKind,string(target.StudyKinds))
                        patch=target.StudyPatches.(obj.SelectedStudyKind);
                        for name=reshape(string(fieldnames(patch)),1,[]),parameters.(name)=patch.(name);end
                    end
                    if ismember("dimension",string({target.Source.Parameters.Name})),parameters.dimension=dimension;end
                    request=mdemat.application.experiment.validateRequest(target.Id,parameters);
                    obj.adoptExample(request.Definition,request.Parameters,request);
                end
            catch failure
                obj.refreshWorkflows(current);rethrow(failure);
            end
        end
        function selectStudyKind(obj,kind)
            %SELECTSTUDYKIND Preserve explicit physics while selecting a study.
            obj.requireIdle();kind=string(kind);
            assert(isscalar(kind),'mdemat:experiment:StudyKind','Choose one study type.');
            entries=obj.problemEntries();keep=arrayfun(@(entry)ismember(obj.SelectedDimension,entry.Dimensions)&& ...
                ismember(kind,string(entry.StudyKinds)),entries);entries=entries(keep);
            assert(~isempty(entries),'mdemat:experiment:StudyKind','This equation and spatial dimension do not support study type %s.',kind);
            position=find(string({entries.Id})==obj.SelectedId,1);
            if isempty(position),position=1;end
            target=entries(position);current=obj.definition(obj.SelectedId);patch=target.StudyPatches.(kind);
            if ismember("dimension",string({target.Source.Parameters.Name})),patch.dimension=obj.SelectedDimension;end
            try
                if target.Id==obj.SelectedId
                    obj.SelectedStudyKind=kind;
                    if isempty(fieldnames(patch)),obj.refreshWorkflows(current);
                    else,obj.ParameterEditor.setValues(patch);end
                else
                    parameters=obj.parameters();
                    for name=reshape(string(fieldnames(patch)),1,[]),parameters.(name)=patch.(name);end
                    request=mdemat.application.experiment.validateRequest(target.Id,parameters);
                    obj.SelectedStudyKind=kind;obj.adoptExample(request.Definition,request.Parameters,request);
                end
            catch failure
                obj.refreshWorkflows(current);rethrow(failure);
            end
        end
        function enterExperiment(obj)
            obj.requireIdle();definition=obj.definition(obj.SelectedId);
            if ~definition.Runnable,error('mdemat:experiment:Unavailable','%s',definition.UnavailableReason);end
            obj.Page="experiment";obj.Controls.SelectionPage.Visible='off';obj.Controls.ExperimentPage.Visible='on';
            % Prepare only a visible experiment page, without running a
            % numerical example or adding another event timer.
            if strcmp(obj.Figure.Visible,'on'),obj.WarmupPending=true;end
        end
        function showSelection(obj)
            obj.requireIdle();obj.Page="selection";
            obj.WarmupPending=false;
            obj.Controls.ExperimentPage.Visible='off';obj.Controls.SelectionPage.Visible='on';
        end
        function status=prepareWorker(obj)
            %PREPAREWORKER Start the owned process without running an example.
            obj.requireIdle();obj.WarmupPending=false;
            assert(~obj.Closing&&~obj.SessionRequired, ...
                'mdemat:experiment:NewSessionRequired','Apply the current source in a new MATLAB session first.');
            obj.ensureWorkerSession();
            if ~obj.WorkerSession.IsRunning
                obj.WorkerSession.start();
                obj.InterfaceStatistics.WorkerPrewarms=obj.InterfaceStatistics.WorkerPrewarms+1;
            end
            obj.updateWorkerStatus(true);status=obj.workerStatus();
        end
        function status=workerStatus(obj)
            %WORKERSTATUS Read-only readiness; it never starts a process.
            status=struct('State',"STOPPED",'PID',NaN,'Ready',false,'Running',false);
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession)
                status.State=obj.WorkerSession.State;status.PID=obj.WorkerSession.PID;
                status.Ready=obj.WorkerSession.IsReady;status.Running=obj.WorkerSession.IsRunning;
            end
        end
        function status=sourceWatchStatus(obj)
            %SOURCEWATCHSTATUS Observation mode; no native handles are exposed.
            active=~isempty(obj.SourceWatch);mode="scan";if active,mode="events";end
            status=struct('Mode',mode,'Active',active,'RegisteredDirectories',obj.SourceWatchDirectoryCount, ...
                'DataProbeInterval',obj.SourceProbeInterval,'FullProbeInterval',obj.FullSourceProbeInterval, ...
                'FallbackReason',obj.SourceWatchFailure);
        end
        function loadSample(obj)
            obj.requireIdle();definition=obj.definition(obj.SelectedId);
            if ~isfield(definition,'SampleParameters'),error('mdemat:experiment:Sample','This entry has not declared a study example.');end
            if isfield(definition,'SampleAvailable')&&~definition.SampleAvailable
                error('mdemat:experiment:Sample','%s',join(definition.SampleDiagnostics,newline));
            end
            obj.setParameters(definition.SampleParameters);
            obj.Controls.Status.Text='Example configuration loaded; review the model and output settings before running.';
        end
        function setParameters(obj,parameters)
            obj.requireIdle();
            if ~isstruct(parameters)||~isscalar(parameters)||~mdemat.utils.base.isPlainValue(parameters)
                error('mdemat:experiment:InvalidParameter','Parameters must be a plain scalar struct.');
            end
            resolved=struct();
            if obj.SelectedId~="mergePlasmaResults"
                % The public validator inspects only this managed entry and
                % validates once. Reuse its exact result in the UI instead of
                % resolving the same defaults/personal file a second time.
                resolved=mdemat.application.experiment.validateRequest(obj.SelectedId,parameters);
                definition=resolved.Definition;parameters=resolved.Parameters;
            else
                % A postprocessor's required paths remain editable before
                % their directories exist; execution still validates them.
                definition=mdemat.application.experiment.exampleDefinition(obj.SelectedId);
                unknown=setdiff(string(fieldnames(parameters)),string({definition.Parameters.Name}));
                if ~isempty(unknown)
                    error('mdemat:experiment:UnknownParameter','This entry does not declare parameter %s.',join(unknown,', '));
                end
            end
            position=find(string({obj.Catalog.Id})==obj.SelectedId,1);obj.Catalog(position)=definition;
            obj.ParameterConflict="";obj.PendingDefinition=struct();
            obj.displayParameters(definition,parameters,false,resolved);
            obj.markParametersReviewed();
        end
        function parameters=parameters(obj)
            % Editing commits an override; resetting restores inheritance.
            parameters=obj.ParameterEditor.parameters();
        end
        function run=runSelected(obj,options)
            arguments
                obj
                options.queued (1,1) logical = true
                options.isolated (1,1) logical = true
            end
            % The controller verifies all source bytes immediately before
            % invocation and binds them to this reviewed interface stamp.
            % Do not hash the entire tree twice for the same button press.
            obj.requireIdle();obj.refreshSource(force=true);
            if obj.SessionRequired,error('mdemat:experiment:NewSessionRequired','Loaded algorithm classes changed. Use New session to open the current configuration.');end
            request=mdemat.application.experiment.validateRequest(obj.SelectedId,obj.parameters());
            [framePolicy,frameTimes]=obj.frameSettings(request.EffectiveParameters);
            obj.ParameterConflict="";
            obj.markParametersReviewed();
            % CONFIGURE publishes its IDLE transition synchronously. Mark
            % it before that notification so one new run has one initial
            % presentation, including when a controller is being reused.
            obj.RenderedState="";
            obj.LivePlotEpoch=obj.LivePlotEpoch+1;obj.LivePlotClock=[];
            obj.LivePlotQuiet=1/obj.displayFrameRate();obj.LivePlotPacing=struct();
            obj.LiveRateClock=[];obj.LiveRateUpdates=0;obj.InterfaceStatistics.RequestedFramesPresented=0;
            obj.LastProgressRefresh=[];obj.WarmupPending=false;
            obj.InterfaceStatistics.LatestQuietSeconds=obj.LivePlotQuiet;
            obj.InterfaceStatistics.LiveFramesPerSecond=0;
            if isempty(obj.Controller)
                obj.Controller=mdemat.application.experiment.ExperimentRun(request,sourceStamp=obj.SourceStatus.Stamp);
                obj.Subscription=addlistener(obj.Controller,'Changed',@(~,~)obj.runChanged());
            else
                obj.Controller.configure(request,sourceStamp=obj.SourceStatus.Stamp);
            end
            obj.enterExperiment();
            obj.WarmupPending=false;
            obj.LiveFrameSequence=0;obj.PresentedCaptureCount=0;obj.ReplayPlaying=obj.liveFiguresEnabled();obj.ManualReplay=false;
            if obj.ReplayPlaying,obj.Controls.Replay.Text='Pause snapshots';else,obj.Controls.Replay.Text='Play snapshots';end
            obj.LivePlotDismissed=false;obj.LivePlotError="";obj.releaseLivePlot();
            obj.RenderedCapturedCount=-1;obj.Controls.CapturedFrame.Items={'Follow latest accepted state'};
            obj.Controls.CapturedFrame.ItemsData={'latest'};obj.Controls.CapturedFrame.Value='latest';
            obj.Controls.LiveView.Items={'First available physical field'};
            obj.Controls.LiveView.ItemsData={'none'};obj.Controls.LiveView.Value='none';obj.Controls.LiveView.Enable='off';
            obj.refreshRun();run=obj.Controller;
            if options.queued&&options.isolated
                % The window owns one reusable process; the run retains the
                % same numerical accepted-state contract as direct calls.
                obj.ensureWorkerSession();
                run.queue(isolated=true,workerThreads=obj.Controls.WorkerThreads.Value, ...
                    session=obj.WorkerSession,autoPoll=false, ...
                    liveVisualization=logical(obj.liveFiguresEnabled())||framePolicy=="timeNodes", ...
                    maxPlotPoints=obj.Controls.PlotBudget.Value, ...
                    visualizationInterval=1/obj.displayFrameRate(), ...
                    visualizationFraction=obj.Controls.VisualBudget.Value/100, ...
                    visualizationMode=framePolicy,visualizationTimes=frameTimes);
            elseif options.queued
                run.queue(isolated=false,workerThreads=obj.Controls.WorkerThreads.Value, ...
                    maxPlotPoints=obj.Controls.PlotBudget.Value, ...
                    visualizationMode=framePolicy,visualizationTimes=frameTimes);
            else
                run.run(maxPlotPoints=obj.Controls.PlotBudget.Value, ...
                    visualizationMode=framePolicy,visualizationTimes=frameTimes);
            end
        end
        function saveConfiguration(obj,file)
            request=mdemat.application.experiment.validateRequest(obj.SelectedId,obj.parameters());
            record=struct('Schema','MdeMat.experimentConfiguration','Version','1.0.0','OptionsSchema','flat', ...
                'Example',request.Id,'Parameters',request.Parameters);
            record.Execution=struct('WorkerThreads',obj.Controls.WorkerThreads.Value, ...
                'MaxPlotPoints',obj.Controls.PlotBudget.Value, ...
                'FrameRate',obj.displayFrameRate(),'VisualizationFraction',obj.Controls.VisualBudget.Value/100, ...
                'ScaleMode',string(obj.Controls.ScaleMode.Value));
            mdemat.utils.io.writeRecord(file,record,overwrite=logical(obj.optionValue("overwrite",false)));
        end
        function file=exportOptions(obj,file)
            % Export a reusable data preset, not a GUI session/checkpoint.
            request=mdemat.application.experiment.validateRequest(obj.SelectedId,obj.parameters());
            values=request.Configuration.FileValues;
            for key=reshape(string(fieldnames(request.Parameters)),1,[])
                if key~="configFile",values.(key)=request.Parameters.(key);end
            end
            for key=["outputDirectory","outputFile","inputDir","outputDir","referenceFile"]
                if isfield(values,key)&&strlength(string(values.(key)))>0
                    pathValue=string(values.(key));
                    if ~java.io.File(char(pathValue)).isAbsolute(),values.(key)=string(fullfile(pwd,pathValue));end
                end
            end
            file=mdemat.application.experiment.writeOptions(file,values,overwrite=logical(obj.optionValue("overwrite",false)));
        end
        function loadConfiguration(obj,file)
            obj.requireIdle();info=dir(file);
            if isempty(info)||info.bytes>1024^2,error('mdemat:experiment:Configuration','The configuration does not exist or exceeds 1 MiB.');end
            record=mdemat.utils.io.readRecord(file);
            if ~isstruct(record)||~isscalar(record)||~all(isfield(record,{'Schema','Version','Example','Parameters'}))|| ...
                    string(record.Schema)~="MdeMat.experimentConfiguration"||string(record.Version)~="1.0.0"
                error('mdemat:experiment:Configuration','An MdeMat 1.0.0 experiment configuration is required.');
            end
            legacySession=~isfield(record,'OptionsSchema');
            if ~legacySession
                assert(isscalar(string(record.OptionsSchema))&&string(record.OptionsSchema)=="flat", ...
                    'mdemat:experiment:Configuration','Unsupported options schema.');
            end
            [record.Example,parameters,migration]=mdemat.application.experiment.migrateSavedExample( ...
                record.Example,record.Parameters,legacySession);
            definition=mdemat.application.experiment.exampleDefinition(record.Example);
            if legacySession
                parameters=mdemat.application.experiment.migrateSavedOptions(definition,parameters,true);
            end
            if isfield(parameters,'smoke'),parameters=rmfield(parameters,'smoke');end
            threads=1;plotBudget=12000;frameRate=20;visualFraction=1;scaleMode="expand";
            framePolicy="realtime";frameTimes=[];
            if isfield(record,'Execution')
                assert(isstruct(record.Execution)&&isscalar(record.Execution)&& ...
                    isfield(record.Execution,'WorkerThreads')&& ...
                    isempty(setdiff(string(fieldnames(record.Execution)), ...
                    ["WorkerThreads","MaxPlotPoints","FrameRate","VisualizationFraction","ScaleMode", ...
                    "VisualizationMode","VisualizationTimes"])), ...
                    'mdemat:experiment:Configuration','Valid independent-worker execution settings are required.');
                threads=record.Execution.WorkerThreads;
                validateattributes(threads,{'double'},{'scalar','real','finite','positive','integer','<=',256}, ...
                    'loadConfiguration','WorkerThreads');
                if isfield(record.Execution,'MaxPlotPoints')
                    plotBudget=record.Execution.MaxPlotPoints;
                    validateattributes(plotBudget,{'double'},{'scalar','real','finite','integer','>=',16,'<=',200000}, ...
                        'loadConfiguration','MaxPlotPoints');
                end
                if isfield(record.Execution,'FrameRate')
                    frameRate=record.Execution.FrameRate;
                    validateattributes(frameRate,{'double'},{'scalar','real','finite','positive','<=',60});
                end
                if isfield(record.Execution,'VisualizationFraction')
                    visualFraction=record.Execution.VisualizationFraction;
                    validateattributes(visualFraction,{'double'},{'scalar','real','finite','>=',.01,'<=',1});
                end
                if isfield(record.Execution,'ScaleMode')
                    scaleMode=string(record.Execution.ScaleMode);
                    assert(isscalar(scaleMode)&&ismember(scaleMode,["auto","expand"]), ...
                        'mdemat:experiment:Configuration','Display range mode must be auto or expand.');
                end
                if isfield(record.Execution,'VisualizationMode'),framePolicy=string(record.Execution.VisualizationMode);end
                if isfield(record.Execution,'VisualizationTimes'),frameTimes=record.Execution.VisualizationTimes;end
                validateFrameSettings(framePolicy,frameTimes);
            end
            if framePolicy=="timeNodes"&&~isempty(frameTimes)
                assert(ismember("plotTimes",string({definition.Parameters.Name})), ...
                    'mdemat:experiment:Configuration','This example does not declare a timed observation schedule.');
                if isfield(parameters,'plotTimes')
                    assert(isequal(reshape(parameters.plotTimes,1,[]),reshape(frameTimes,1,[])), ...
                        'mdemat:experiment:Configuration','Old display times conflict with explicit plotTimes.');
                else
                    parameters.plotTimes=reshape(frameTimes,1,[]);
                end
            end
            request=mdemat.application.experiment.validateRequest(record.Example,parameters);
            obj.selectExample(request.Id);obj.setParameters(request.Parameters);obj.enterExperiment();
            obj.Controls.WorkerThreads.Value=threads;obj.Controls.PlotBudget.Value=plotBudget;
            obj.Controls.DisplayRate.Value=min(60,max(1,frameRate));obj.Controls.VisualBudget.Value=100*visualFraction;
            obj.Controls.ScaleMode.Value=char(scaleMode);obj.scaleModeChanged();
            obj.framePolicyChanged();
            if strlength(migration)>0,obj.Controls.Status.Text=char(migration);end
        end
        function selectSettings(obj,group)
            group=string(group);
            assert(isscalar(group)&&ismember(group,["general","algorithm","physics","study","display","advanced"]), ...
                'mdemat:experiment:SettingsGroup','Unknown settings group.');
            changed=group~=obj.SettingsGroup;
            if changed,obj.Controls.SpecificSearch.Value='';end
            obj.SettingsGroup=group;setIfChanged(obj.Controls.Workflow,'Value',char(group));
            obj.Controls.MainDeck.SelectedTab=obj.Controls.SettingsPage;obj.renderSettings();
            if changed,scroll(obj.Controls.SettingsBody,'top');end
        end
        function showResults(obj)
            obj.Controls.MainDeck.SelectedTab=obj.Controls.ResultsPage;
        end
        function resetOption(obj,name)
            obj.requireIdle();obj.ParameterEditor.reset(name);
        end
        function showCapturedFrame(obj,index)
            %SHOWCAPTUREDFRAME Inspect a retained accepted frame without rerunning.
            assert(~isempty(obj.Controller)&&isvalid(obj.Controller)&&string(obj.Controller.Definition.Id)==obj.SelectedId, ...
                'mdemat:experiment:NoCapturedFrame','Run an experiment with requested time nodes first.');
            frames=obj.Controller.CapturedFrames;
            validateattributes(index,{'double'},{'scalar','integer','positive','<=',numel(frames)});
            obj.updateCapturedFrames();obj.Controls.CapturedFrame.Value=char(string(index));
            obj.ReplayPlaying=false;obj.Controls.Replay.Text='Play snapshots';
            obj.renderCapturedFrame(frames{index});
        end
        function manifest=exportTables(obj,directory)
            result=obj.displayedResult();
            if isempty(result)||isempty(fieldnames(result.Tables)),error('mdemat:experiment:NoTables','The selected result has no exportable numerical tables.');end
            tables=mdemat.application.experiment.scientificTables(result.Tables);
            if isempty(fieldnames(tables)),error('mdemat:experiment:NoTables','The selected result has no accuracy or physical-diagnostic tables.');end
            manifest=mdemat.utils.io.writeTables(directory,tables,prefix="experiment",createDirectory=true, ...
                overwrite=logical(obj.optionValue("overwrite",false)),metadata=struct('Version','1.0.0','Problem',result.Problem, ...
                'Experiment',result.Experiment,'ResultSource',string(obj.Controls.ResultSource.Value)));
        end
        function exportReport(obj,file)
            if isempty(obj.Controller),error('mdemat:experiment:NoReport','No experiment has been run.');end
            record=obj.scientificReport();
            mdemat.utils.io.writeRecord(file,record,overwrite=logical(obj.optionValue("overwrite",false)));
        end
        function refreshSource(obj,options)
            arguments
                obj
                options.force (1,1) logical = false
                options.watchOnly (1,1) logical = false
            end
            if obj.SourceRefreshing||obj.Closing||~isgraphics(obj.Figure),return;end
            obj.SourceRefreshing=true;guard=onCleanup(@()obj.endSourceRefresh());
            obj.InterfaceStatistics.SourceChecks=obj.InterfaceStatistics.SourceChecks+1;
            try
                if ~options.force&&~obj.sourceMayHaveChanged(options.watchOnly)
                    obj.InterfaceStatistics.SourceUnchangedSkips=obj.InterfaceStatistics.SourceUnchangedSkips+1;
                    return;
                end
                [catalog,state]=mdemat.application.experiment.refreshExampleCatalog(obj.SourceStatus,force=options.force);
                obj.LastFullSourceProbe=tic;
                if obj.SourceWatchResetNeeded,obj.initializeSourceWatch();end
                if ~obj.isActive()
                    if ~isempty(mdemat.common.execution.currentControl())&&state.Changed
                        obj.Controls.Source.Text='Source changed; waiting for the current numerical scope to finish.';return;
                    end
                    state=mdemat.application.experiment.refreshRuntime(catalog,state);
                end
            catch failure
                obj.Controls.Source.Text='Source refresh failed. Edits are retained; correct the source and refresh.';
                obj.Controls.Source.Tooltip=failure.message;
                if obj.isActive(),obj.Controller.sourceChanged(strings(0,1),reason=string(failure.message));end
                rethrow(failure);
            end
            if state.RequiresNewSession&&~obj.SessionRequired
                obj.SessionRequired=true;
                obj.Controls.Source.Text='Loaded definitions changed. A new session is required.';
                if obj.isActive(),obj.Controller.sourceChanged(state.LoadedDefinitionChanges);
                else,obj.applyCapabilities(false);end
            end
            if obj.SessionRequired&&~obj.isActive(),obj.releaseWorkerSession();end
            repair=options.force&&~isempty(fieldnames(obj.PendingDefinition));
            fileChanged=obj.configurationFileChanged(options.force);
            if ~state.Changed&&~repair
                if fileChanged,obj.refreshConfigurationFile(options.force);end
                return;
            end
            if obj.isActive()
                obj.Controls.Source.Text='Source changed. Stopping safely and retaining accepted results before refresh.';
                obj.Controls.Source.Tooltip=char(join(state.SourceChanges,newline));
                obj.Controller.sourceChanged(state.SourceChanges);return;
            end
            if ~options.force&&obj.hasEditingFocus()
                obj.Controls.Source.Text='Source changed. Finish the current edit or use Refresh source to synchronize.';return;
            end
            obj.SessionRequired=obj.SessionRequired||state.RequiresNewSession;
            oldIndex=find(string({obj.Catalog.Id})==obj.SelectedId,1);
            if isempty(oldIndex)
                obj.Catalog=catalog;obj.SourceStatus=state;obj.updateCategories();obj.applyCapabilities(false);
                obj.Controls.Source.Text='The selected entry was removed. Its draft is retained; choose another problem.';
                obj.Controls.NewSession.Enable='on';return;
            end
            old=obj.Catalog(oldIndex);
            if ~isempty(fieldnames(obj.PendingDefinition))&&obj.PendingDefinition.Id==obj.SelectedId
                old=obj.PendingDefinition;
            end
            values=[];parseError="";
            try
                values=obj.parameters();
            catch failure
                parseError=string(failure.message);
            end
            obj.Catalog=catalog;obj.SourceStatus=state;
            obj.updateCategories();
            position=find(string({catalog.Id})==obj.SelectedId,1);
            if isempty(position)
                obj.ParameterConflict="The selected entry was removed from the catalog. Its edits have not been executed; choose another entry.";
            else
                current=catalog(position);obj.SelectedProblemId=string(current.CanonicalId);
                obj.refreshWorkflows(current);obj.updateIntroduction(current);
                if strlength(parseError)==0
                    [values,conflicts]=mdemat.application.experiment.reconcileExampleParameters(old,current,values);
                    obj.displayParameters(current,values);
                    % The editor retains removed edited keys as resettable conflicts.
                    obj.renderSpecificRows();
                    if current.Runnable&&current.Id~="mergePlasmaResults"
                        try
                            mdemat.application.experiment.validateRequest(current.Id,values);
                        catch failure
                            conflicts(end+1,1)="Retained edits require correction: "+string(failure.message);
                        end
                    end
                    obj.ParameterConflict=messageText(conflicts);
                    obj.PendingDefinition=struct();
                else
                    obj.ParameterConflict="Incomplete edits are retained. Correct them before running: "+parseError;
                    obj.PendingDefinition=old;
                    obj.displayParameters(current,obj.ParameterEditor.snapshot().Explicit,true);
                end
                obj.refreshList();
            end
            description="Source parameters and descriptions synchronized";
            if ~isempty(state.Diagnostics),description="Source interface needs correction: "+join(state.Diagnostics,"；");end
            if strlength(obj.ParameterConflict)>0,description="Edits retained. Review parameter conflicts.";end
            if obj.SessionRequired,description=description+" | Loaded classes changed; use a new session.";end
            obj.Controls.Source.Text=char(description);
            obj.Controls.Source.Tooltip=char(messageText([state.SourceChanges(:);state.Diagnostics(:);obj.ParameterConflict]));
            obj.Controls.NewSession.Enable='on';
            obj.framePolicyChanged();obj.applyCapabilities(false);
            rehash path
            if ~obj.SessionRequired&&any(endsWith(state.SourceChanges,"/workbenchTheme.m"))
                obj.Theme=mdemat.application.experiment.workbenchTheme();
                obj.Figure.Color=obj.Theme.Paper;obj.applyTheme();obj.ParameterEditor.setTheme(obj.Theme);
            end
            % Saved accepted values can be re-presented after an ordinary
            % postprocessor fix; numerical methods are never rerun here.
            obj.invalidateResultViews();obj.resultChanged();
        end
        function file=openSource(obj)
            definition=obj.definition(obj.SelectedId);file=definition.AbsolutePath;
            edit(char(file));
        end
        function record=newSession(obj,options)
            arguments
                obj
                options.launch (1,1) logical = true
            end
            obj.requireIdle();request=mdemat.application.experiment.validateRequest(obj.SelectedId,obj.parameters());
            record=mdemat.application.experiment.openExperimentSession(request,launch=options.launch, ...
                workerThreads=obj.Controls.WorkerThreads.Value,maxPlotPoints=obj.Controls.PlotBudget.Value, ...
                frameRate=obj.displayFrameRate(),visualizationFraction=obj.Controls.VisualBudget.Value/100, ...
                scaleMode=string(obj.Controls.ScaleMode.Value));
            obj.Controls.Source.Text='Configuration saved. The new session will load current source independently.';
        end
        function view=plotSelectedView(obj,options)
            arguments
                obj
                options.visible (1,1) string {mustBeMember(options.visible,["on","off"])} = "on"
            end
            result=obj.displayedResult();id=string(obj.Controls.Views.Value);
            if isempty(result)||isempty(obj.Presentation),error('mdemat:experiment:NoResult','No accepted result is available to plot.');end
            views=obj.Presentation.Views;index=find(string({views.Id})==id,1);
            if isempty(index),error('mdemat:experiment:NoView','Select an available result view first.');end
            view=mdemat.application.experiment.plotResultView(result,views(index),visible=options.visible, ...
                maxPoints=obj.Controls.PlotBudget.Value);
            view.Owner.setView(string(obj.Controls.ViewAngle.Value));
            view.Owner.setScaleMode(string(obj.Controls.ScaleMode.Value));
            if options.visible=="on"
                % An explicit user plot request should finish with its own
                % native window in front. The low-level renderer restores
                % CurrentFigure to protect noninteractive callers/exports.
                view.Owner.show();
            end
        end
        function selectLiveView(obj,id)
            %SELECTLIVEVIEW Change only the displayed physical variable.
            arguments
                obj
                id (1,1) string
            end
            if isempty(obj.Controller)||~isvalid(obj.Controller)
                error('mdemat:experiment:LiveViewInactive','There is no running experiment.');
            end
            obj.Controller.selectLiveView(id);
            obj.Controls.LiveView.Value=char(id);obj.LivePlotDismissed=false;
            obj.LivePlotClock=[];obj.LivePlotQuiet=.25;
            obj.Controls.ViewNote.Text='Waiting for an actual accepted state of the selected variable. The previous field keeps its original label.';
        end
        function manifest=exportSolution(obj,file)
            result=obj.displayedResult();
            if isempty(result),error('mdemat:experiment:NoResult','The selected source has no accepted result.');end
            record=mdemat.application.experiment.portableResult(result);
            mdemat.utils.io.writeRecord(file,record,overwrite=logical(obj.optionValue("overwrite",false)));
            manifest=struct('File',string(file),'Schema',string(record.Schema),'Omissions',record.Omissions,'ResumeSupported',false);
        end
        function exportPlot(obj,file)
            previous=get(groot,'CurrentFigure');
            guard=onCleanup(@()cleanupExport([],previous));
            [~,~,extension]=fileparts(file);
            if ~ismember(lower(string(extension)),[".png",".pdf",".svg"])
                error('mdemat:experiment:FigureFormat','Solution figures support PNG, PDF or SVG.');
            end
            if isfile(file)&&~logical(obj.optionValue("overwrite",false)),error('mdemat:io:FileExists','The destination figure file already exists.');end
            selection=string(obj.Controls.CapturedFrame.Value);
            if selection~="latest"&&~isempty(obj.Controller)&&isvalid(obj.Controller)&& ...
                    string(obj.Controller.Definition.Id)==obj.SelectedId
                frames=obj.Controller.CapturedFrames;index=str2double(selection);
                assert(isfinite(index)&&index>=1&&index<=numel(frames), ...
                    'mdemat:experiment:NoCapturedFrame','The selected retained frame is unavailable.');
                frame=frames{index};angle=string(obj.Controls.ViewAngle.Value);range=string(obj.Controls.ScaleMode.Value);
                plot=mdemat.application.experiment.ResultPlot(visible="off");
                % One guard owns release and focus restoration, in that order.
                clear guard
                guard=onCleanup(@()cleanupExport(plot,previous));
                plot.update(frame,drawMode="none");plot.setView(angle);plot.setScaleMode(range);
                exportgraphics(plot.Figure,file,'Resolution',160);return;
            end
            view=obj.plotSelectedView(visible="off");clear guard
            guard=onCleanup(@()cleanupExport(view,previous));
            if numel(view.Figures)~=1,error('mdemat:experiment:FigureExport','The selected view must own one independent Figure.');end
            exportgraphics(view.Figures(1),file,'Resolution',160);
        end
        function close(obj)
            if ~isvalid(obj),return;end
            controller=obj.Controller;
            if ~isempty(controller)&&isvalid(controller)&&ismember(controller.State,["RUNNING","QUEUED"])
                obj.Closing=true;obj.LivePlotDismissed=true;obj.releaseLivePlot();controller.cancel();
                if ~isvalid(obj),return;end
                if isgraphics(obj.Figure),obj.Figure.Visible='off';end
                if isvalid(controller)&&controller.State=="RUNNING",return;end
            end
            delete(obj);
        end
        function delete(obj)
            obj.releaseServiceTimer();
            obj.releaseLivePlot();
            obj.releaseWorkerSession();
            subscription=obj.Subscription;obj.Subscription=[];
            if ~isempty(subscription)&&isvalid(subscription),delete(subscription);end
            controller=obj.Controller;obj.Controller=[];
            if ~isempty(controller)&&isvalid(controller),controller.cancel();end
            obj.releaseSourceWatch();
            editor=obj.ParameterEditor;obj.ParameterEditor=[];
            if ~isempty(editor)&&isvalid(editor),delete(editor);end
            if ~isempty(obj.Figure)&&isgraphics(obj.Figure)
                obj.Figure.CloseRequestFcn=[];obj.Figure.UserData=[];delete(obj.Figure);
            end
        end
    end
    methods (Access=private)
        function adoptExample(obj,definition,parameters,resolved)
            % Adopt an actual entry only after a caller has validated any
            % parameter transfer. Ordinary selections still load its defaults.
            sameSelection=obj.SelectedId==string(definition.Id);
            obj.SelectedProblemId=string(definition.CanonicalId);
            if obj.BrowsingFamily~=string(definition.Family),obj.Controls.Search.Value='';end
            obj.BrowsingFamily=string(definition.Family);obj.Controls.Family.Value=char(obj.BrowsingFamily);
            obj.Controls.CategoryBody.Visible='on';obj.Controls.Welcome.Visible='off';
            if ~ismember(string(definition.CanonicalId),string(obj.Controls.Examples.ItemsData)),obj.Controls.Search.Value='';end
            obj.SelectedId=string(definition.Id);obj.refreshList();
            obj.updateIntroduction(definition);
            % Returning through the same category/case is navigation, not a
            % request to replace the user's experimental parameters.
            if sameSelection,obj.refreshWorkflows(definition);obj.applyCapabilities(false);return;end
            obj.ParameterConflict="";obj.PendingDefinition=struct();
            if definition.Runnable
                if isempty(fieldnames(resolved))
                    obj.setParameters(parameters);
                else
                    position=find(string({obj.Catalog.Id})==definition.Id,1);obj.Catalog(position)=definition;
                    obj.displayParameters(definition,parameters,false,resolved);obj.markParametersReviewed();
                end
            else
                obj.displayParameters(definition,parameters);
            end
            if ~isempty(obj.Controller)&&isvalid(obj.Controller)&&obj.Controller.Definition.Id==obj.SelectedId
                obj.updateResults();
            else
                obj.Controls.ResultSource.Items={'No accepted result for this problem'};
                obj.Controls.ResultSource.ItemsData={'none'};obj.Controls.ResultSource.Value='none';obj.resultChanged();
                obj.Controls.Progress.Text='This problem has not been run';obj.Controls.Resources.Text='Elapsed - | Memory not sampled';
                obj.RenderedCapturedCount=-1;obj.Controls.CapturedFrame.Items={'Follow latest accepted state'};
                obj.Controls.CapturedFrame.ItemsData={'latest'};obj.Controls.CapturedFrame.Value='latest';obj.Controls.CapturedFrame.Enable='off';
            end
            obj.Controls.Status.Text='Ready: configure the experiment, then run';
        end
        function updateIntroduction(obj,definition)
            problem=obj.definition(definition.CanonicalId);
            title=fieldText(problem,'EquationTitle',fieldText(problem,'Title',definition.Name));
            obj.Controls.Description.Value=cellstr(splitlines(obj.introduction(definition)));
            equation=fieldText(definition,'Equation',"");
            if strlength(equation)>0&&~startsWith(equation,"$"),equation="$"+equation+"$";end
            obj.Controls.Equation.Text=char(equation);
            obj.Controls.ExperimentTitle.Text=char(title+"  ·  "+fieldText(definition,'WorkflowTitle',definition.Name));
            obj.Controls.Help.Value=cellstr(splitlines(string(definition.ParameterDescription)));
            sampleNote="Sample uses its own dimension and study settings. Load sample replaces the current setup.";
            obj.Controls.SampleDescription.Value=cellstr(splitlines(sampleNote+newline+newline+ ...
                fieldText(definition,'SampleDescription',"A finite-size study configuration for this entry.")));
            sample=definition.DefaultParameters;
            if isfield(definition,'SampleParameters'),sample=definition.SampleParameters;end
            obj.Controls.SampleJSON.Value=cellstr(splitlines(mdemat.application.experiment.formatOptionsJSON(sample,prettyPrint=true)));
            obj.Controls.Enter.Enable=onOff(definition.Runnable);
        end
        function displayParameters(obj,definition,parameters,preserveDraft,resolved)
            if nargin<4,preserveDraft=false;end
            if nargin<5,resolved=struct();end
            previous=struct();if preserveDraft,previous=obj.ConfigurationInfo;end
            effective=definition.SourceDefaults;origins=struct();
            obj.ConfigurationInfo=struct();inherited=definition.SourceDefaults;
            if definition.Runnable
                try
                    if isempty(fieldnames(resolved))
                        [effective,obj.ConfigurationInfo]=resolveOptionsFromSource(definition.Source,parameters,previous);
                    else
                        effective=resolved.EffectiveParameters;obj.ConfigurationInfo=resolved.Configuration;
                    end
                    parameters=normalizedExplicit(parameters,effective);
                    origins=obj.ConfigurationInfo.Origins;inherited=obj.ConfigurationInfo.Defaults;
                    for key=fieldnames(obj.ConfigurationInfo.FileValues).'
                        inherited.(key{1})=obj.ConfigurationInfo.FileValues.(key{1});
                    end
                catch failure
                    obj.ParameterConflict="Options need correction: "+string(failure.message);
                    for key=fieldnames(parameters).',effective.(key{1})=parameters.(key{1});end
                end
            end
            obj.EffectiveOptions=effective;
            obj.ParameterEditor.configure(definition,parameters,effective,origins, ...
                preserveDraft=preserveDraft,inherited=inherited);
            obj.ConfigurationFileStat=[];label='Options file...';tooltip='Defaults < personalized file < edits. Reset a field to inherit its value again.';
            if isfield(obj.ConfigurationInfo,'File')&&strlength(obj.ConfigurationInfo.File)>0
                [~,name,extension]=fileparts(obj.ConfigurationInfo.File);label=char(name+extension);
                tooltip=char(obj.ConfigurationInfo.File+newline+"SHA-256: "+obj.ConfigurationInfo.FileSHA256);
                info=dir(obj.ConfigurationInfo.File);if ~isempty(info),obj.ConfigurationFileStat=[info.bytes,info.datenum];end
            end
            setIfChanged(obj.Controls.OptionsFile,'Text',label);setIfChanged(obj.Controls.OptionsFile,'Tooltip',tooltip);
            obj.refreshWorkflows(definition);obj.renderSettings();obj.applyCapabilities(false);obj.framePolicyChanged();
        end
        function buildWindow(obj)
            oldUnits=get(groot,'Units');guard=onCleanup(@()set(groot,'Units',oldUnits));
            set(groot,'Units','pixels');screen=get(groot,'ScreenSize');
            position=mdemat.utils.visual.figurePositions(1,screen,size=[1440,940],margin=40);
            obj.Figure=uifigure('Name','MdeMat Research Workbench | 1.0.0','Visible','off', ...
                'Position',position,'CloseRequestFcn',@(~,~)obj.close());
            obj.Figure.Color=obj.Theme.Paper;
            frame=uigridlayout(obj.Figure,[3,1]);frame.Padding=18;frame.RowHeight={38,32,'1x'};frame.RowSpacing=12;
            % Independent panels keep header grids responsive when a visible
            % R2025b window is resized; no manual pixel layout is needed.
            brandPanel=uipanel(frame,'BorderType','none');
            brandPanel.Layout.Row=1;brandPanel.Layout.Column=1;
            brand=uigridlayout(brandPanel,[1,3]);brand.Padding=0;brand.ColumnWidth={38,'1x',260};
            obj.Controls.Seal=uilabel(brand,'Text','M','HorizontalAlignment','center', ...
                'FontWeight','bold','FontSize',17);
            obj.Controls.Brand=uilabel(brand,'Text','MdeMat Research Workbench','FontSize',25);
            obj.Controls.Motto=uilabel(brand,'Text','NUMERICAL EXPERIMENTS  |  1.0.0', ...
                'HorizontalAlignment','right');
            sourcePanel=uipanel(frame,'BorderType','none');
            sourcePanel.Layout.Row=2;sourcePanel.Layout.Column=1;
            source=uigridlayout(sourcePanel,[1,5]);source.ColumnWidth={'1x',95,110,110,155};source.Padding=0;
            obj.Controls.Source=uilabel(source,'Text','Source synchronized | Checked while idle');
            obj.Controls.EditSource=uibutton(source,'Text','Open source','ButtonPushedFcn',@(~,~)obj.perform(@()obj.openSource()));
            obj.Controls.RefreshSource=uibutton(source,'Text','Refresh source','ButtonPushedFcn',@(~,~)obj.perform(@()obj.refreshSource(force=true)));
            obj.Controls.NewSession=uibutton(source,'Text','New session','Tooltip','Open the current configuration with fresh source definitions in an independent MATLAB session.', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.newSession()));
            obj.Controls.Utilities=uidropdown(source,'Items',{'Data tools','Merge plasma study results'}, ...
                'ItemsData',{'<tools>','mergePlasmaResults'}, ...
                'Tooltip','Data utilities. Selecting one does not run it.', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.openUtility()));
            obj.Controls.SelectionPage=uipanel(frame,'BorderType','none');
            obj.Controls.ExperimentPage=uipanel(frame,'BorderType','none','Visible','off');
            obj.Controls.SelectionPage.Layout.Row=3;obj.Controls.SelectionPage.Layout.Column=1;
            obj.Controls.ExperimentPage.Layout.Row=3;obj.Controls.ExperimentPage.Layout.Column=1;
            obj.buildSelectionPage();obj.buildExperimentPage();
            obj.applyTheme();
        end
        function buildSelectionPage(obj)
            grid=uigridlayout(obj.Controls.SelectionPage,[4,1]);grid.RowHeight={32,106,'1x',40};
            obj.Controls.SelectionTitle=uilabel(grid,'Text','Choose a mathematical problem','FontSize',22,'FontWeight','bold');
            cards=uigridlayout(grid,[2,3]);cards.Padding=0;cards.RowSpacing=8;cards.ColumnSpacing=10;
            obj.Controls.CategoriesGrid=cards;
            families=unique(string({obj.Catalog.Family}),'stable');labels=strings(size(families));
            obj.Controls.CategoryButtons=gobjects(1,numel(families));
            for k=1:numel(families)
                family=families(k);entries=obj.browsableCatalog();entries=entries(string({entries.Family})==family);
                labels(k)=fieldText(entries(1),'FamilyTitle',family);
                noun="problems";if numel(entries)==1,noun="problem";end
                button=uibutton(cards,'Text',char(labels(k)+"  ·  "+numel(entries)+" "+noun), ...
                    'FontSize',15,'FontWeight','bold', ...
                    'ButtonPushedFcn',@(~,~)obj.perform(@()obj.chooseFamily(family)));
                button.UserData=family;
                obj.Controls.CategoryButtons(k)=button;
            end
            body=uigridlayout(grid,[1,1]);body.Padding=0;
            obj.Controls.Welcome=uitextarea(body,'Editable','off','FontSize',17, ...
                'Value',{'Start with a mathematical problem.','','1  Choose a family, then review the model, initial and boundary data, and study purpose.', ...
                '2  Configure the spatial method, mesh and time integrator for that same problem.', ...
                '3  Observe progress, then inspect the accepted solution, accuracy and physical diagnostics.','', ...
                'Numerics run in an independent MATLAB process. Browsing and editing do not start an experiment.'});
            obj.Controls.CategoryBody=uipanel(body,'BorderType','none','Visible','off');
            obj.Controls.Welcome.Layout.Row=1;obj.Controls.CategoryBody.Layout.Row=1;
            obj.Controls.Welcome.Layout.Column=1;obj.Controls.CategoryBody.Layout.Column=1;
            content=uigridlayout(obj.Controls.CategoryBody,[1,2]);content.ColumnWidth={min(300,round(obj.Figure.Position(3)*.25)),'1x'};content.Padding=0;
            list=uigridlayout(content,[3,1]);list.RowHeight={30,30,'1x'};list.Padding=0;
            obj.Controls.Search=uieditfield(list,'text','Placeholder','Find a problem', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.filterChanged()));
            obj.Controls.Family=uidropdown(list,'Items',cellstr(labels),'ItemsData',cellstr(families), ...
                'Value',char(families(1)),'ValueChangedFcn',@(~,~)obj.perform(@()obj.chooseFamily(obj.Controls.Family.Value)));
            obj.Controls.Examples=uilistbox(list,'Items',{' '},'ItemsData',{' '}, ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.chooseExample()));
            detail=uigridlayout(content,[5,1]);detail.RowHeight={34,34,70,'1x',130};detail.Padding=0;
            filters=uigridlayout(detail,[1,4]);filters.Padding=0;filters.ColumnWidth={110,'1x',90,'1x'};
            uilabel(filters,'Text','Spatial dimension');
            obj.Controls.ProblemDimension=uidropdown(filters,'Items',{'No spatial dimension'},'ItemsData',{0}, ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.selectDimension(obj.Controls.ProblemDimension.Value)));
            uilabel(filters,'Text','Study type');
            obj.Controls.StudyKind=uidropdown(filters,'Items',{'Simulation'},'ItemsData',{'simulation'}, ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.selectStudyKind(obj.Controls.StudyKind.Value)));
            workflow=uigridlayout(detail,[1,2]);workflow.Padding=0;workflow.ColumnWidth={110,'1x'};
            uilabel(workflow,'Text','Experiment recipe');
            obj.Controls.ExperimentWorkflow=uidropdown(workflow,'Items',{'Select a problem'},'ItemsData',{''}, ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.selectWorkflow(obj.Controls.ExperimentWorkflow.Value)));
            obj.Controls.Equation=uilabel(detail,'Text','','Interpreter','latex','HorizontalAlignment','left');
            obj.Controls.Description=uitextarea(detail,'Editable','off','FontSize',14);
            sample=uigridlayout(detail,[1,2]);sample.ColumnWidth={'1x','1x'};
            obj.Controls.SampleDescription=uitextarea(sample,'Editable','off');
            obj.Controls.SampleJSON=uitextarea(sample,'Editable','off','FontName','Monospaced');
            footer=uigridlayout(grid,[1,2]);footer.ColumnWidth={'1x',220};footer.Padding=0;
            uilabel(footer,'Text','Choose a family, then a problem. Source defaults synchronize while explicit edits are retained.','WordWrap','on');
            obj.Controls.Enter=uibutton(footer,'Text','Configure experiment >','FontWeight','bold', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.enterExperiment()));
        end
        function buildExperimentPage(obj)
            page=uigridlayout(obj.Controls.ExperimentPage,[3,1]);
            page.RowHeight={38,68,'1x'};page.Padding=[0,8,0,0];page.RowSpacing=12;
            navigation=uigridlayout(page,[1,4]);navigation.ColumnWidth={120,'1x',160,140};navigation.Padding=0;
            obj.Controls.Back=uibutton(navigation,'Text','< Problems','ButtonPushedFcn',@(~,~)obj.perform(@()obj.showSelection()));
            obj.Controls.ExperimentTitle=uilabel(navigation,'FontWeight','bold','FontSize',16);
            obj.Controls.LoadSample=uibutton(navigation,'Text','Load study example','ButtonPushedFcn',@(~,~)obj.perform(@()obj.loadSample()));
            obj.Controls.InspectResults=uibutton(navigation,'Text','Inspect results','ButtonPushedFcn',@(~,~)obj.showResults());
            status=uigridlayout(page,[3,3]);status.ColumnWidth={'1x',140,150};status.RowHeight={22,20,18};status.RowSpacing=3;status.Padding=0;
            obj.Controls.Status=uilabel(status,'Text','Ready','FontWeight','bold');
            obj.Controls.Run=uibutton(status,'Text','Run experiment','ButtonPushedFcn',@(~,~)obj.perform(@()obj.runSelected()));
            obj.Controls.Run.Layout.Row=[1,2];obj.Controls.Run.Layout.Column=2;
            obj.Controls.Cancel=uibutton(status,'Text','Stop and retain','Enable','off','ButtonPushedFcn',@(~,~)obj.cancelRun());
            obj.Controls.Cancel.Layout.Row=[1,2];obj.Controls.Cancel.Layout.Column=3;
            obj.Controls.Progress=uilabel(status,'Text','No numerical progress yet');obj.Controls.Progress.Layout.Row=2;obj.Controls.Progress.Layout.Column=1;
            obj.Controls.Resources=uilabel(status,'Text','Elapsed - | Memory not sampled');obj.Controls.Resources.Layout.Row=3;obj.Controls.Resources.Layout.Column=[1,3];
            workspace=uigridlayout(page,[1,2]);workspace.ColumnWidth={178,'1x'};workspace.Padding=0;workspace.ColumnSpacing=18;obj.Controls.Workspace=workspace;
            workflow=uigridlayout(workspace,[4,1]);workflow.Padding=[0,10,0,0];workflow.RowHeight={24,220,38,'1x'};
            uilabel(workflow,'Text','EXPERIMENT SETUP','FontWeight','bold');
            obj.Controls.Workflow=uilistbox(workflow,'Items',{'General','Algorithm','Physics','Study','Display','Advanced'}, ...
                'ItemsData',{'general','algorithm','physics','study','display','advanced'},'Value','general', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.selectSettings(obj.Controls.Workflow.Value)));
            obj.Controls.ResetSection=uibutton(workflow,'Text','Reset this section','Tooltip','Remove edits in this section; inherit current file/default values.', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.ParameterEditor.resetGroup(obj.SettingsGroup)));
            uilabel(workflow,'Text','Edit values directly. Reset restores inheritance. Live figures open separately; Results provides the complete workspace for analysis.', ...
                'WordWrap','on','VerticalAlignment','top','FontColor',obj.Theme.Muted);
            deck=uitabgroup(workspace);obj.Controls.MainDeck=deck;
            obj.Controls.SettingsPage=uitab(deck,'Title','Experiment settings');obj.Controls.ResultsPage=uitab(deck,'Title','Results & analysis');
            settings=uigridlayout(obj.Controls.SettingsPage,[4,1]);settings.Padding=[18,14,18,14];settings.RowHeight={28,42,104,'1x'};settings.RowSpacing=12;settings.Scrollable='on';
            obj.Controls.SettingsTitle=uilabel(settings,'Text','General','FontWeight','bold','FontSize',18);
            obj.Controls.SettingsHint=uilabel(settings,'Text','Experiment inputs and execution resources.','WordWrap','on');
            obj.Controls.SettingsBody=settings;
            top=uipanel(settings,'BorderType','none');top.Layout.Row=3;obj.Controls.GroupControls=top;
            stack=uigridlayout(top,[1,1]);stack.Padding=0;
            obj.Controls.GeneralPanel=uipanel(stack,'BorderType','none');obj.Controls.DisplayPanel=uipanel(stack,'BorderType','none','Visible','off');
            for name=["GeneralPanel","DisplayPanel"],obj.Controls.(name).Layout.Row=1;obj.Controls.(name).Layout.Column=1;end
            columns=mdemat.application.experiment.OptionEditor.columnWidths();
            general=uigridlayout(obj.Controls.GeneralPanel,[3,1]);general.Padding=[4,0,4,0];general.RowHeight={28,30,30};general.RowSpacing=7;
            uilabel(general,'Text','Saved sessions and personalized options');
            actions=uigridlayout(general,[1,4]);actions.Padding=0;actions.ColumnSpacing=8;
            obj.Controls.Save=uibutton(actions,'Text','Save session','ButtonPushedFcn',@(~,~)obj.chooseConfiguration(true));
            obj.Controls.Load=uibutton(actions,'Text','Load session','ButtonPushedFcn',@(~,~)obj.chooseConfiguration(false));
            obj.Controls.ExportOptions=uibutton(actions,'Text','Export options','ButtonPushedFcn',@(~,~)obj.perform(@()obj.chooseOptionsExport()));
            obj.Controls.OptionsFile=uibutton(actions,'Text','Options file...','ButtonPushedFcn',@(~,~)obj.perform(@()obj.chooseOptionsFile()));
            fileActions=uigridlayout(general,[1,2]);fileActions.Padding=0;fileActions.ColumnWidth={175,'1x'};
            obj.Controls.ClearOptionsFile=uibutton(fileActions,'Text','Clear options file','ButtonPushedFcn',@(~,~)obj.perform(@()obj.clearOptionsFile()));
            uilabel(fileActions,'Text','Defaults < personalized file < explicit edits.','WordWrap','on');
            display=uigridlayout(obj.Controls.DisplayPanel,[3,3]);display.Padding=[4,0,4,0];display.RowHeight={30,30,34};display.ColumnWidth=columns;display.RowSpacing=6;display.ColumnSpacing=12;
            label=uilabel(display,'Text','Simulation interval','FontWeight','bold');label.Layout.Row=1;label.Layout.Column=1;
            obj.Controls.TimeInterval=uilabel(display,'Text','Steady problem');obj.Controls.TimeInterval.Layout.Row=1;obj.Controls.TimeInterval.Layout.Column=[2,3];
            obj.Controls.ObservationModeLabel=uilabel(display,'Text','Output schedule','FontWeight','bold');
            obj.Controls.ObservationModeLabel.Layout.Row=2;obj.Controls.ObservationModeLabel.Layout.Column=1;
            obj.Controls.ObservationMode=uidropdown(display, ...
                'Items',{'Continuous','Every interval','Specified times'},'ItemsData',{'continuous','interval','times'}, ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.selectObservationMode(obj.Controls.ObservationMode.Value)));
            obj.Controls.ObservationMode.Layout.Row=2;obj.Controls.ObservationMode.Layout.Column=2;
            obj.Controls.ObservationCount=uilabel(display,'Text','');obj.Controls.ObservationCount.Layout.Row=2;obj.Controls.ObservationCount.Layout.Column=3;
            obj.Controls.FramePolicyNote=uilabel(display,'Text','Rendering resources are in Advanced.','WordWrap','on');
            obj.Controls.FramePolicyNote.Layout.Row=3;obj.Controls.FramePolicyNote.Layout.Column=[1,3];
            obj.Controls.ResourcePanel=uipanel(stack,'BorderType','none','Visible','off');
            obj.Controls.ResourcePanel.Layout.Row=1;obj.Controls.ResourcePanel.Layout.Column=1;
            resources=uigridlayout(obj.Controls.ResourcePanel,[6,3]);resources.Padding=[4,0,4,0];
            resources.RowHeight={30,30,30,30,30,30};resources.RowSpacing=6;resources.ColumnSpacing=12;resources.ColumnWidth=columns;
            label=uilabel(resources,'Text','Worker threads');label.Layout.Row=1;label.Layout.Column=1;
            obj.Controls.WorkerThreads=uieditfield(resources,'numeric','HorizontalAlignment','left','Limits',[1,256], ...
                'RoundFractionalValues','on','Value',1,'Tooltip','Computational threads in the reusable worker only.');
            obj.Controls.WorkerThreads.Layout.Row=1;obj.Controls.WorkerThreads.Layout.Column=2;
            obj.Controls.WarmWorker=uibutton(resources,'Text','Prepare worker','ButtonPushedFcn',@(~,~)obj.perform(@()obj.prepareWorker()));
            obj.Controls.WarmWorker.Layout.Row=1;obj.Controls.WarmWorker.Layout.Column=3;
            label=uilabel(resources,'Text','Numerical worker');label.Layout.Row=2;label.Layout.Column=1;obj.Controls.WorkerState=uilabel(resources,'Text','Worker not started');
            obj.Controls.WorkerState.Layout.Row=2;obj.Controls.WorkerState.Layout.Column=[2,3];
            label=uilabel(resources,'Text','Preview point limit');label.Layout.Row=3;label.Layout.Column=1;
            obj.Controls.PlotBudget=uieditfield(resources,'numeric','HorizontalAlignment','left','Value',12000,'Limits',[16,200000],'RoundFractionalValues','on');
            obj.Controls.PlotBudget.Layout.Row=3;obj.Controls.PlotBudget.Layout.Column=2;
            label=uilabel(resources,'Text','Drawing budget (%)');label.Layout.Row=4;label.Layout.Column=1;
            obj.Controls.VisualBudget=uieditfield(resources,'numeric','HorizontalAlignment','left','Value',100,'Limits',[1,100]);
            obj.Controls.VisualBudget.Layout.Row=4;obj.Controls.VisualBudget.Layout.Column=2;
            obj.Controls.DisplayRateLabel=uilabel(resources,'Text','Preview FPS');obj.Controls.DisplayRateLabel.Layout.Row=5;obj.Controls.DisplayRateLabel.Layout.Column=1;
            obj.Controls.DisplayRate=uieditfield(resources,'numeric','HorizontalAlignment','left','Value',20,'Limits',[1,60]);
            obj.Controls.DisplayRate.Layout.Row=5;obj.Controls.DisplayRate.Layout.Column=2;
            label=uilabel(resources,'Text','Comparison range');label.Layout.Row=6;label.Layout.Column=1;
            obj.Controls.ScaleMode=uidropdown(resources,'Items',{'Keep and expand','Automatic each frame'}, ...
                'ItemsData',{'expand','auto'},'Value','expand','ValueChangedFcn',@(~,~)obj.perform(@()obj.scaleModeChanged()));
            obj.Controls.ScaleMode.Layout.Row=6;obj.Controls.ScaleMode.Layout.Column=2;
            editor=uipanel(settings,'BorderType','none');editor.Layout.Row=4;obj.Controls.OptionEditor=editor;
            form=uigridlayout(editor,[2,1]);form.Padding=0;form.RowHeight={32,'1x'};form.RowSpacing=12;
            obj.Controls.SpecificSearch=uieditfield(form,'text','Placeholder','Find a parameter by name, description or mathematical role', ...
                'ValueChangedFcn',@(~,~)obj.renderSpecificRows());
            holder=uipanel(form,'BorderType','none');
            obj.ParameterEditor=mdemat.application.experiment.OptionEditor(holder,changedFcn=@(~,change)obj.editorChanged(change),theme=obj.Theme);
            obj.Controls.Editor=obj.ParameterEditor;
            resultHost=uigridlayout(obj.Controls.ResultsPage,[1,1]);resultHost.Padding=0;
            results=uitabgroup(resultHost,'SelectionChangedFcn',@(~,~)obj.resultTabChanged());obj.Controls.ResultTabs=results;
            summaryTab=uitab(results,'Title','Views');tableTab=uitab(results,'Title','Tables');reportTab=uitab(results,'Title','Report');helpTab=uitab(results,'Title','Help');
            obj.Controls.ReportTab=reportTab;
            overview=uigridlayout(summaryTab,[7,1]);overview.Padding=12;overview.RowSpacing=8;
            overview.RowHeight={32,140,32,32,48,34,34};overview.Scrollable='on';
            obj.Controls.ResultSource=uidropdown(overview,'Items',{'No accepted result'},'ItemsData',{'none'},'ValueChangedFcn',@(~,~)obj.resultChanged());
            obj.Controls.Summary=uitextarea(overview,'Editable','off','FontSize',13,'Value',{'Accepted solutions, accuracy and physical diagnostics appear here after a run.'});
            snapshots=uigridlayout(overview,[1,3]);snapshots.Padding=0;snapshots.ColumnWidth={'1x','2x',130};snapshots.ColumnSpacing=8;
            obj.Controls.LiveView=uidropdown(snapshots,'Items',{'First available physical field'},'ItemsData',{'none'}, ...
                'Enable','off','Tooltip','Choose one physical variable or direction. This does not change the numerical problem.', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.liveViewChanged()));
            obj.Controls.CapturedFrame=uidropdown(snapshots,'Items',{'Follow latest accepted state'},'ItemsData',{'latest'}, ...
                'Enable','off','Tooltip','Replay actual retained time-node frames. Computation continues while an older frame is displayed.', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.capturedFrameChanged()));
            obj.Controls.Replay=uibutton(snapshots,'Text','Pause snapshots','Enable','off', ...
                'Tooltip','Show every retained plotTimes frame in order. Playback does not rerun mathematics.', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.toggleReplay()));
            viewing=uigridlayout(overview,[1,2]);viewing.Padding=0;viewing.ColumnWidth={'1x',180};viewing.ColumnSpacing=8;
            obj.Controls.Views=uidropdown(viewing,'Items',{'No saved result views'},'ItemsData',{'none'},'ValueChangedFcn',@(~,~)obj.viewChanged());
            obj.Controls.ViewAngle=uidropdown(viewing,'Items',{'Physical view','Surface / 3D','XY plane','XZ plane','YZ plane'}, ...
                'ItemsData',{'auto','surface','xy','xz','yz'},'Tooltip','Change the camera only; physical 3D coordinates and numerical data are preserved.', ...
                'ValueChangedFcn',@(~,~)obj.perform(@()obj.viewAngleChanged()));
            obj.Controls.ViewNote=uilabel(overview,'Text','Every solution view opens in its own Figure. Retained nodes can be inspected without rerunning.','WordWrap','on');
            buttons=uigridlayout(overview,[1,3]);buttons.ColumnWidth={'1x','1x',100};buttons.Padding=0;
            obj.Controls.PlotView=uibutton(buttons,'Text','Plot result view','Enable','off', ...
                'Tooltip','Plot the saved result view selected above, usually at terminal time, in an independent Figure. This is separate from time-node replay.', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.plotSelectedView()));
            obj.Controls.ShowFigures=uibutton(buttons,'Text','Show figure','Tooltip','Show the selected retained time frame, or the latest live frame.', ...
                'ButtonPushedFcn',@(~,~)obj.perform(@()obj.showFigures()));
            obj.Controls.CloseWorkerFigures=uibutton(buttons,'Text','Close live','Enable','off','ButtonPushedFcn',@(~,~)obj.perform(@()obj.closeWorkerFigures()));
            exports=uigridlayout(overview,[1,2]);exports.Padding=0;
            obj.Controls.ExportPlot=uibutton(exports,'Text','Export figure','Enable','off', ...
                'Tooltip','Export the selected retained time-node frame; when following latest, export the selected saved result view.', ...
                'ButtonPushedFcn',@(~,~)obj.choosePlotExport());
            obj.Controls.ExportSolution=uibutton(exports,'Text','Raw accepted MAT','Enable','off','Tooltip','Advanced: full supported numerical data, potentially large. This is not a resumable checkpoint.', ...
                'ButtonPushedFcn',@(~,~)obj.chooseSolutionExport());
            t=uigridlayout(tableTab,[5,1]);t.RowHeight={38,28,28,'1x',34};t.Padding=[8,8,8,8];
            uilabel(t,'Text','Bounded preview of the selected result. Export retains all scientific rows.','WordWrap','on');
            obj.Controls.Tables=uidropdown(t,'Items',{'No tables'},'ValueChangedFcn',@(~,~)obj.showTable());
            obj.Controls.TableInfo=uilabel(t,'Text','Complete and partially accepted results are distinguished.');
            obj.Controls.Table=uitable(t,'Data',cell(0,0),'ColumnEditable',false);
            buttons=uigridlayout(t,[1,2]);buttons.Padding=0;
            obj.Controls.Export=uibutton(buttons,'Text','Export scientific tables','Enable','off','ButtonPushedFcn',@(~,~)obj.chooseExport());
            uilabel(buttons,'Text','Accuracy / conservation / diagnostics','WordWrap','on');
            r=uigridlayout(reportTab,[3,1]);r.RowHeight={150,'1x',34};r.Padding=[8,8,8,8];
            obj.Controls.ReportTree=uitree(r,'SelectionChangedFcn',@(~,event)obj.reportSelected(event), ...
                'NodeExpandedFcn',@(~,event)obj.expandReportNode(event.Node));
            obj.Controls.Report=uitextarea(r,'Editable','off','FontName','Monospaced');
            obj.Controls.ExportReport=uibutton(r,'Text','Export accuracy, timing and memory summary','Enable','off','ButtonPushedFcn',@(~,~)obj.chooseReport());
            h=uigridlayout(helpTab,[2,1]);h.RowHeight={'1x','1x'};h.Padding=[8,8,8,8];
            obj.Controls.Help=uitextarea(h,'Editable','off','FontName','Monospaced');obj.Controls.Log=uitextarea(h,'Editable','off');
            obj.renderSettings();
        end
        function applyTheme(obj)
            % Style only this window, once. No timer walks the component tree.
            theme=obj.Theme;components=findall(obj.Figure);
            for component=reshape(components,1,[])
                if isprop(component,'FontName'),component.FontName=theme.BodyFont;end
                if isprop(component,'FontSize'),component.FontSize=13;end
                if isprop(component,'FontColor'),component.FontColor=theme.Ink;end
                if isa(component,'matlab.ui.container.GridLayout')
                    component.BackgroundColor=theme.Paper;
                elseif isprop(component,'BackgroundColor')&&~isa(component,'matlab.ui.control.Label')
                    component.BackgroundColor=theme.Panel;
                end
                if isa(component,'matlab.ui.control.Button')
                    component.BackgroundColor=theme.QingWash;component.FontColor=theme.Qing;
                end
            end
            obj.Controls.Seal.BackgroundColor=theme.Zhu;obj.Controls.Seal.FontColor=[1,1,1];
            obj.Controls.Seal.FontSize=17;obj.Controls.Seal.FontName=theme.HeadingFont;
            for name=["Brand","SelectionTitle","ExperimentTitle"]
                obj.Controls.(name).FontName=theme.HeadingFont;obj.Controls.(name).FontColor=theme.Qing;
            end
            obj.Controls.Brand.FontSize=21;obj.Controls.SelectionTitle.FontSize=20;
            obj.Controls.ExperimentTitle.FontSize=15;obj.Controls.Motto.FontColor=theme.Muted;
            obj.Controls.Source.FontColor=theme.Muted;
            obj.Controls.Equation.FontSize=19;obj.Controls.Equation.FontColor=theme.Qing;
            obj.Controls.Welcome.FontSize=15;obj.Controls.Welcome.FontName=theme.BodyFont;
            obj.Controls.Description.FontSize=13;
            for name=["Report","SampleJSON"]
                obj.Controls.(name).FontName=theme.CodeFont;obj.Controls.(name).FontSize=12;
            end
            for button=reshape(obj.Controls.CategoryButtons,1,[])
                button.FontName=theme.BodyFont;button.FontSize=14;button.FontWeight='bold';
            end
            obj.Controls.Run.BackgroundColor=theme.Zhu;obj.Controls.Run.FontColor=[1,1,1];
            obj.Controls.Enter.BackgroundColor=theme.Qing;obj.Controls.Enter.FontColor=[1,1,1];
            obj.Controls.Cancel.BackgroundColor=theme.ZhuWash;obj.Controls.Cancel.FontColor=theme.Zhu;
            obj.Controls.Status.FontColor=theme.Qing;
        end
        function text=introduction(~,d)
            text=fieldText(d,'Title',d.Name)+newline+newline+ ...
                "Mathematical problem and significance"+newline+fieldText(d,'ScientificDescription',d.Description)+newline+newline+ ...
                "Purpose"+newline+fieldText(d,'Purpose',d.Description)+newline+newline+ ...
                "Available numerical methods"+newline+fieldText(d,'SolverChoices',"Select a method declared by the original entry.")+newline+newline+ ...
                "Scope and assumptions"+newline+fieldText(d,'Scope',"The original mathematical constraints remain authoritative.")+newline+newline+ ...
                "Workflow"+newline+fieldText(d,'Usage',"Open the experiment, configure its parameters and run explicitly.")+newline+newline+ ...
                "Visualization"+newline+fieldText(d,'VisualizationDescription',"Use the original entry's mathematical views.")+newline+newline+ ...
                "Mathematical equation (TeX)"+newline+fieldText(d,'Equation',"")+newline+newline+string(d.UnavailableReason);
        end
        function refreshList(obj)
            query=lower(string(obj.Controls.Search.Value));family=string(obj.Controls.Family.Value);keep=false(1,numel(obj.Catalog));
            for index=1:numel(keep)
                d=obj.Catalog(index);haystack=lower(fieldText(d,'EquationTitle',d.Title)+" "+d.Name+" "+d.Description+" "+d.Id);
                visible=d.BrowserVisible&&d.Id==d.CanonicalId;
                keep(index)=visible&&string(d.Family)==family&&(strlength(query)==0||contains(haystack,query));
            end
            selected=obj.Catalog(keep);
            if isempty(selected),obj.Controls.Examples.Items={'No matching problems'};obj.Controls.Examples.ItemsData={''};obj.Controls.Enter.Enable='off';return;end
            labels=arrayfun(@(entry)fieldText(entry,'EquationTitle',entry.Title),selected);
            for index=1:numel(selected)
                if ~selected(index).Runnable,labels(index)=labels(index)+" (source contract needs correction)";end
                if isfield(selected,'BrowserVisible')&&~selected(index).BrowserVisible
                    labels(index)=labels(index)+" (advanced configuration)";
                end
            end
            setIfChanged(obj.Controls.Examples,'Items',cellstr(labels));
            setIfChanged(obj.Controls.Examples,'ItemsData',cellstr(string({selected.Id})));
            id=obj.SelectedProblemId;if ~ismember(id,string({selected.Id})),id=selected(1).Id;end
            setIfChanged(obj.Controls.Examples,'Value',char(id));
        end
        function filterChanged(obj)
            obj.refreshList();id=string(obj.Controls.Examples.Value);
            obj.CapabilitiesKey="";
            if strlength(id)==0,obj.Controls.Run.Enable='off';return;end
            if id~=obj.SelectedProblemId,obj.selectProblem(id);
            else
                definition=obj.definition(obj.SelectedId);obj.applyCapabilities(false);obj.Controls.Enter.Enable=onOff(definition.Runnable);
            end
        end
        function chooseExample(obj)
            id=string(obj.Controls.Examples.Value);if strlength(id)>0,obj.selectProblem(id);end
        end

        function entries=problemEntries(obj)
            entries=obj.Catalog(string({obj.Catalog.CanonicalId})==obj.SelectedProblemId);
        end
        function refreshWorkflows(obj,definition)
            entries=obj.problemEntries();
            dimensions=unique([entries.Dimensions],'stable');
            current=definition.Dimensions(1);
            if isfield(obj.EffectiveOptions,'dimension')&&ismember(obj.EffectiveOptions.dimension,definition.Dimensions)
                current=obj.EffectiveOptions.dimension;
            elseif ismember(obj.SelectedDimension,definition.Dimensions)
                current=obj.SelectedDimension;
            end
            obj.SelectedDimension=current;
            labels=string(dimensions)+"D";labels(dimensions==0)="No spatial dimension";
            setIfChanged(obj.Controls.ProblemDimension,'Items',cellstr(labels));
            setIfChanged(obj.Controls.ProblemDimension,'ItemsData',num2cell(dimensions));
            setIfChanged(obj.Controls.ProblemDimension,'Value',current);
            dimensionEntries=entries(arrayfun(@(entry)ismember(current,entry.Dimensions),entries));
            kinds=strings(1,0);
            for entry=reshape(dimensionEntries,1,[])
                kinds=union(kinds,reshape(string(entry.StudyKinds),1,[]),'stable');
            end
            own=reshape(string(definition.StudyKinds),1,[]);matches=false(size(own));
            for index=1:numel(own)
                matches(index)=patchMatches(definition.StudyPatches.(own(index)),obj.EffectiveOptions);
            end
            candidates=own(matches);if isempty(candidates),candidates=own;end
            kind=candidates(1);
            if ismember(obj.SelectedStudyKind,candidates),kind=obj.SelectedStudyKind;end
            obj.SelectedStudyKind=kind;
            order=["simulation","space","time","joint","accuracy","boundary","benchmark","reference","regime","utility"];
            kinds=order(ismember(order,kinds));labels=arrayfun(@studyKindLabel,kinds);
            setIfChanged(obj.Controls.StudyKind,'Items',cellstr(labels));setIfChanged(obj.Controls.StudyKind,'ItemsData',cellstr(kinds));
            setIfChanged(obj.Controls.StudyKind,'Value',char(kind));
            selected=dimensionEntries(arrayfun(@(entry)ismember(kind,string(entry.StudyKinds)),dimensionEntries));
            labels=arrayfun(@(item)fieldText(item,'WorkflowTitle',item.Name),selected);
            setIfChanged(obj.Controls.ExperimentWorkflow,'Items',cellstr(labels));
            setIfChanged(obj.Controls.ExperimentWorkflow,'ItemsData',cellstr(string({selected.Id})));
            setIfChanged(obj.Controls.ExperimentWorkflow,'Value',char(definition.Id));
        end
        function renderSpecificRows(obj)
            hidden=strings(1,0);
            snapshot=obj.ParameterEditor.snapshot();
            timeDraft=any(ismember(string(fieldnames(snapshot.RawDraft)),["finalTime","plotInterval","plotTimes"]));
            if obj.SettingsGroup=="display"&&strlength(obj.ParameterConflict)==0&&~timeDraft
                try
                    plan=mdemat.application.experiment.observationPlan(obj.EffectiveOptions);
                    if ~plan.HasTime||plan.Selection=="continuous",hidden=["plotInterval","plotTimes"];
                    elseif plan.Selection=="interval",hidden="plotTimes";
                    else,hidden="plotInterval";end
                catch
                    % Incompatible inherited values remain visible for repair.
                end
            end
            obj.ParameterEditor.setFilter(obj.SettingsGroup,string(obj.Controls.SpecificSearch.Value),hidden=hidden);
        end
        function editorChanged(obj,~)
            try
                values=obj.ParameterEditor.parameters();definition=obj.definition(obj.SelectedId);
                obj.ParameterConflict="";obj.displayParameters(definition,values,true);
                if strlength(obj.ParameterConflict)==0,obj.PendingDefinition=struct();obj.markParametersReviewed();
                else,obj.Controls.Status.Text=char(obj.ParameterConflict);end
            catch failure
                obj.ParameterConflict="Options need correction: "+string(failure.message);
                obj.Controls.Status.Text=char(obj.ParameterConflict);
                % A separate invalid text field must not leave valid edited
                % dimension/study controls showing an obsolete UI selection.
                obj.EffectiveOptions=obj.ParameterEditor.previewValues();
                obj.refreshWorkflows(obj.definition(obj.SelectedId));
            end
            obj.framePolicyChanged();obj.applyCapabilities(false);
        end
        function value=optionValue(obj,key,fallback)
            value=fallback;if isfield(obj.EffectiveOptions,key),value=obj.EffectiveOptions.(key);end
        end
        function value=liveFiguresEnabled(obj)
            value=isequal(obj.optionValue("plot",false),true);
        end
        function value=displayFrameRate(obj)
            value=obj.optionValue("frameRate",obj.Controls.DisplayRate.Value);
            if ~isnumeric(value)||~isscalar(value)||~isfinite(value)||value<=0,value=obj.Controls.DisplayRate.Value;end
            value=min(60,value);
        end
        function renderSettings(obj)
            group=obj.SettingsGroup;
            titles=struct('general','General','algorithm','Algorithm','physics','Physics','study','Study','display','Display','advanced','Advanced');
            hints=struct('general','Execution resources, input files and output settings.', ...
                'algorithm','Discretization, mesh, time integration, step sizes and numerical tolerances.', ...
                'physics','Domain, coefficients, physical parameters and model data.', ...
                'study','Time horizon, refinement levels and mathematical assessment.', ...
                'display','Choose output times within the simulation interval. Rendering resources are in Advanced.', ...
                'advanced','Rendering resources, numerical-worker resources and structured source options.');
            setIfChanged(obj.Controls.SettingsTitle,'Text',titles.(group));setIfChanged(obj.Controls.SettingsHint,'Text',hints.(group));
            setIfChanged(obj.Controls.GeneralPanel,'Visible',onOff(group=="general"));setIfChanged(obj.Controls.DisplayPanel,'Visible',onOff(group=="display"));
            setIfChanged(obj.Controls.ResourcePanel,'Visible',onOff(group=="advanced"));
            height=0;bodyHeight='1x';
            if group=="general",height=104;elseif group=="display",height=106;
            elseif group=="advanced",height=210;bodyHeight=240;end
            setIfChanged(obj.Controls.GroupControls,'Visible',onOff(height>0));
            setIfChanged(obj.Controls.SettingsBody,'RowHeight',{28,42,height,bodyHeight});obj.renderSpecificRows();
        end
        function openUtility(obj)
            id=string(obj.Controls.Utilities.Value);if id=="<tools>",return;end
            obj.requireIdle();obj.selectExample(id);obj.enterExperiment();
            obj.Controls.Utilities.Value='<tools>';
        end

        function chooseOptionsFile(obj)
            obj.requireIdle();[file,folder]=uigetfile({'*.json;*.txt','Options data (*.json, *.txt)';'*.*','All files'},'Select personalized options');
            if isequal(file,0),return;end

            parameters=obj.parameters();
            parameters.configFile=string(fullfile(folder,file));obj.setParameters(parameters);
        end
        function chooseOptionsExport(obj)
            [file,folder]=uiputfile({'*.json','Plain options JSON'},'Export reusable options',char(obj.SelectedId+"-options.json"));
            if isequal(file,0),return;end
            obj.exportOptions(fullfile(folder,file));
        end
        function clearOptionsFile(obj)
            parameters=obj.parameters();if isfield(parameters,'configFile'),parameters=rmfield(parameters,'configFile');end
            obj.setParameters(parameters);
        end


        function applyCapabilities(obj,active)
            index=find(string({obj.Catalog.Id})==obj.SelectedId,1);
            if isempty(index),obj.Controls.Run.Enable='off';obj.Controls.Enter.Enable='off';return;end
            d=obj.Catalog(index);
            key=obj.SelectedId+"|"+string(active)+"|"+obj.SourceStatus.Stamp+"|"+string(obj.SessionRequired)+"|"+obj.ParameterConflict+ ...
                "|"+string(d.Runnable)+"|"+string(d.SampleAvailable);
            if obj.CapabilitiesKey==key,return;end
            obj.CapabilitiesKey=key;
            for name=["Back","LoadSample","Save","Load","SpecificSearch","OptionsFile","ClearOptionsFile", ...
                    "ExportOptions","WorkerThreads","PlotBudget","DisplayRate","VisualBudget","WarmWorker","Utilities","ResetSection","ExperimentWorkflow","ProblemDimension","StudyKind","ObservationMode"]
                obj.Controls.(name).Enable=onOff(~active);
            end
            obj.ParameterEditor.setEnabled(~active);
            obj.Controls.Run.Enable=onOff(~active&&d.Runnable&&~obj.SessionRequired&&strlength(obj.ParameterConflict)==0);
            obj.Controls.Cancel.Enable=onOff(active);obj.Controls.WarmWorker.Enable=onOff(~active&&~obj.SessionRequired);
            obj.Controls.NewSession.Enable=onOff(~active);obj.Controls.LoadSample.Enable=onOff(~active&&d.Runnable&&d.SampleAvailable);
            for key={'ResultSource','Tables','Views'}
                obj.Controls.(key{1}).Enable=onOff(~active);
            end
            result=obj.displayedResult();hasResult=~isempty(result);
            obj.Controls.ShowFigures.Enable=onOff(obj.hasCurrentFrame()||(~active&&hasResult));
            obj.Controls.ExportSolution.Enable=onOff(~active&&hasResult);
            remoteFigures=~isempty(obj.Controller)&&isvalid(obj.Controller)&& ...
                obj.Controller.WorkerInfo.Isolated&&obj.Controller.WorkerInfo.HasFigures;
            localFigures=~isempty(obj.LivePlot)&&isvalid(obj.LivePlot)&& ...
                ~isempty(obj.LivePlot.Figure)&&isgraphics(obj.LivePlot.Figure);
            obj.Controls.CloseWorkerFigures.Enable=onOff(localFigures||(~active&&remoteFigures));
            hasView=~isempty(obj.Presentation)&&~isempty(obj.Presentation.Views)&&hasResult;
            obj.Controls.PlotView.Enable=onOff(~active&&hasView);
            hasCapture=string(obj.Controls.CapturedFrame.Value)~="latest"&&~isempty(obj.Controller)&& ...
                isvalid(obj.Controller)&&~isempty(obj.Controller.CapturedFrames);
            obj.Controls.ExportPlot.Enable=onOff(hasCapture||(~active&&hasView));
        end
        function refreshRun(obj)
            if ~isvalid(obj)||obj.Refreshing||isempty(obj.Controller)||~isvalid(obj.Controller)||~isgraphics(obj.Figure),return;end
            obj.Refreshing=true;guard=onCleanup(@()obj.endRefresh());
            obj.LastProgressRefresh=tic;
            obj.InterfaceStatistics.Updates=obj.InterfaceStatistics.Updates+1;
            run=obj.Controller;active=ismember(run.State,["QUEUED","RUNNING"]);obj.applyCapabilities(active);
            obj.updateLiveViews();
            obj.updateCapturedFrames();
            obj.updateLivePlot();
            if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
            hasFrame=obj.hasCurrentFrame();
            setIfChanged(obj.Controls.ShowFigures,'Enable',onOff(hasFrame||(~active&&~isempty(obj.displayedResult()))));
            if obj.liveFiguresEnabled()&&isprop(run,'FrameError')&&strlength(run.FrameError)>0
                setIfChanged(obj.Controls.ViewNote,'Text',char("Live view is not yet available: "+run.FrameError+ ...
                    ". Numerical computation continues; inspect raw accepted results after completion."));
            end
            labels=struct('IDLE','Ready','QUEUED','Queued','RUNNING','Computing','COMPLETED','Completed','PARTIAL','Stopped: accepted partial results retained','CANCELLED','Cancelled: no accepted results','FAILED','Failed');
            status=string(run.State);if isfield(labels,status),status=string(labels.(status));end
            if active&&run.CancelRequested,status=status+" | Waiting for a safe accepted boundary";end
            if ~active&&isfield(run.ObservationReport,'SourceIdentity')&&~run.ObservationReport.SourceIdentity.Consistent
                status=status+" | Source identity changed; review the report";
            end
            if run.WorkerInfo.Isolated&&active&&(~isfinite(run.WorkerInfo.PID)||run.WorkerInfo.PID<=0)
                status="Starting independent MATLAB worker";
            end
            if run.WorkerInfo.Isolated&&isfinite(run.WorkerInfo.PID)&&run.WorkerInfo.PID>0
                status=status+" · PID "+string(run.WorkerInfo.PID);
                if isfield(run.WorkerInfo,'ProcessReused')&&run.WorkerInfo.ProcessReused,status=status+" | Reusing worker";end
            end
            progress="Numerical progress unavailable";
            resources=string(sprintf('Elapsed %.1f s | Memory not sampled',run.ElapsedSeconds));resourceNote="";
            p=run.Progress;
            if isfield(p,'Phase')
                description=workerPhase(string(p.Phase));
                if isfield(p,'Progress')&&isscalar(p.Progress)&&isfinite(p.Progress),description=description+sprintf(' · %.1f%%',100*p.Progress);
                else,description=description+" | Progress unavailable";end
                if isfield(p,'AcceptedStep'),description=description+sprintf(' | Accepted step %d',p.AcceptedStep);end
                if isfield(p,'Time')&&~isempty(p.Time),description=description+sprintf(' · t=%.8g',p.Time);end
                progress=description;
                if isfield(p,'Memory')
                    if p.Memory.Available,resources=string(sprintf('Elapsed %.1f s | Sampled worker memory %.3f GiB',run.ElapsedSeconds,p.Memory.Bytes/2^30));
                    else,resources=string(sprintf('Elapsed %.1f s | Memory unavailable',run.ElapsedSeconds));
                        if isfield(p.Memory,'Reason'),resourceNote=string(p.Memory.Reason);end
                    end
                end
            end
            cases=p;if ~active,cases=run.ObservationReport;end
            if isfield(cases,'RequestedCases')&&cases.RequestedCases>0&&isfield(cases,'CompletedCases')
                progress=progress+sprintf(' | Case %d/%d',cases.CompletedCases,cases.RequestedCases);
            end
            if ~active&&isfield(run.ObservationReport,'Memory')
                memory=run.ObservationReport.Memory;
                if memory.Available&&isfinite(memory.EndBytes)
                    resources=string(sprintf('Elapsed %.1f s | Sampled memory %.3f GiB | Sampled maximum %.3f GiB (not peak)', ...
                        run.ElapsedSeconds,memory.EndBytes/2^30,memory.SampledMaxBytes/2^30));
                    resourceNote=string(memory.Scope);
                else
                    resources=string(sprintf('Elapsed %.1f s | Memory unavailable',run.ElapsedSeconds));
                    if ~isempty(memory.Samples),resourceNote=string(memory.Samples(end).Reason);end
                end
            end
            setIfChanged(obj.Controls.Status,'Text',char(status));
            setIfChanged(obj.Controls.Progress,'Text',char(progress));
            setIfChanged(obj.Controls.Resources,'Text',char(resources));
            setIfChanged(obj.Controls.Resources,'Tooltip',char(resourceNote));
            lines=string(run.Log);lines=lines(max(1,end-119):end);
            if isfield(run.Error,'Report'),lines(end+1)=string(run.Error.Report);end
            if ~isempty(run.ObservationErrors)
                lines=[lines;"Observation diagnostics (numerical results are unchanged):";string(run.ObservationErrors(:))];
            end
            if ~isequaln(obj.LastLog,lines)
                obj.LastLog=lines;
                obj.Controls.Log.Value=cellstr(mdemat.application.experiment.formatReport(lines,"Log", ...
                    maxLines=180,maxCharacters=18000));
            end
            setIfChanged(obj.Controls.Export,'Enable',onOff(~active&&~isempty(obj.displayedResult())));
            setIfChanged(obj.Controls.ExportReport,'Enable',onOff(~active));
            if obj.RenderedState~=string(run.State)
                obj.RenderedState=string(run.State);
                if ~active,obj.updateResults();end
            end
            if ~active&&obj.Closing,clear guard;delete(obj);end
        end
        function runChanged(obj)
            % Progress is coalesced by the UI clock. Terminal transitions
            % refresh immediately, including a close waiting for acceptance.
            if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
            obj.InterfaceStatistics.ProgressEvents=obj.InterfaceStatistics.ProgressEvents+1;
            if obj.RenderedState~=string(obj.Controller.State)||~obj.isActive()
                obj.perform(@()obj.refreshRun());
            end
        end
        function updateResults(obj)
            obj.invalidateResultViews();
            run=obj.Controller;items=strings(1,0);ids=strings(1,0);
            if ~isempty(run.Result),items(end+1)="Current complete result | "+run.Definition.Name;ids(end+1)="current";end
            if ~isempty(run.PartialResult),items(end+1)="Current accepted partial result | "+run.Definition.Name;ids(end+1)="partial";end
            if isempty(items),items="No accepted result in this run";ids="none";end
            if ~isempty(run.LastSuccessfulResult)&&isempty(run.Result),items(end+1)="Previous successful result (history)";ids(end+1)="history";end
            obj.Controls.ResultSource.Items=cellstr(items);obj.Controls.ResultSource.ItemsData=cellstr(ids);obj.Controls.ResultSource.Value=char(ids(1));
            obj.resultChanged();
        end
        function resultChanged(obj)
            key=string(obj.Controls.ResultSource.Value)+"|"+string(obj.ResultRevision);
            if obj.RenderedResultKey==key,return;end
            obj.RenderedResultKey=key;obj.TableCache=struct();
            result=obj.displayedResult();obj.Controls.Table.Data=cell(0,0);obj.Controls.Table.ColumnName={};
            obj.Controls.TableInfo.Text='This source has no numerical tables. See the report for accepted status and termination details.';
            names={};if ~isempty(result),names=fieldnames(mdemat.application.experiment.scientificTables(result.Tables));end
            obj.Controls.Tables.Items=names;if isempty(names),obj.Controls.Tables.Items={'No tables'};end
            obj.Controls.Export.Enable=onOff(~isempty(names));obj.showTable();obj.populateReport();
            obj.InterfaceStatistics.Presentations=obj.InterfaceStatistics.Presentations+1;
            obj.Presentation=mdemat.application.experiment.resultPresentation(result);
            presentation=obj.Presentation;
            artifacts=strings(0,1);
            if ~isempty(presentation.Artifacts),artifacts=["Output files:";presentation.Artifacts(:)];end
            sourceNote=strings(0,1);
            if ~isempty(obj.Controller)&&string(obj.Controls.ResultSource.Value)~="history"&& ...
                    isfield(obj.Controller.ObservationReport,'SourceIdentity')&&~obj.Controller.ObservationReport.SourceIdentity.Consistent
                sourceNote="Source identity changed during this call. Numerical results are retained; review provenance before reproducing.";
            end
            obj.Controls.Summary.Value=cellstr([presentation.Summary(:);presentation.Limitations(:);sourceNote;artifacts]);
            views=presentation.Views;
            if isempty(views)
                obj.Controls.Views.Items={'No retained plottable data'};obj.Controls.Views.ItemsData={'none'};
                obj.Controls.PlotView.Enable='off';
                obj.Controls.ViewNote.Text='No retained plottable data in this source. Completed numerical tables and diagnostics remain available.';
            else
                obj.Controls.Views.Items=cellstr(string({views.Title}));obj.Controls.Views.ItemsData=cellstr(string({views.Id}));
                obj.Controls.Views.Value=char(views(1).Id);obj.Controls.PlotView.Enable='on';
            end
            obj.Controls.ExportSolution.Enable=onOff(~isempty(result));
            obj.Controls.ExportPlot.Enable=onOff(~isempty(views));
            obj.Controls.ShowFigures.Enable=onOff(obj.hasCurrentFrame()||~isempty(result));obj.viewChanged();
        end
        function result=displayedResult(obj)
            result=[];if isempty(obj.Controller)||~isvalid(obj.Controller),return;end
            switch string(obj.Controls.ResultSource.Value)
                case "current",result=obj.Controller.Result;
                case "partial",result=obj.Controller.PartialResult;
                case "history",result=obj.Controller.LastSuccessfulResult;
            end
        end
        function showTable(obj)
            result=obj.displayedResult();name=string(obj.Controls.Tables.Value);
            if isempty(result)||~isfield(result.Tables,name),return;end
            if isfield(obj.TableCache,name)
                cached=obj.TableCache.(name);
            else
                [view,description]=mdemat.application.experiment.previewTable(result.Tables.(name));
                cached=struct('Data',{cellstr(view)}, ...
                    'Columns',{result.Tables.(name).Properties.VariableNames(1:size(view,2))},'Description',description);
                obj.TableCache.(name)=cached;
                obj.InterfaceStatistics.TablePreviews=obj.InterfaceStatistics.TablePreviews+1;
            end
            setIfChanged(obj.Controls.Table,'Data',cached.Data);
            setIfChanged(obj.Controls.Table,'ColumnName',cached.Columns);
            setIfChanged(obj.Controls.TableInfo,'Text',char(string(obj.Controls.ResultSource.Value)+ ...
                " · "+result.Problem+" / "+result.Experiment+" · "+cached.Description));
        end
        function populateReport(obj)
            delete(obj.Controls.ReportTree.Children);obj.TreeCount=0;record=obj.scientificReport();
            obj.ReportRecord=record;obj.ReportExpanded=false;
            obj.appendReportNode(obj.Controls.ReportTree,"Scientific summary / accuracy and physical diagnostics",record,"Report",0);
            obj.Controls.Report.Value=cellstr([mdemat.application.experiment.formatReport(record); ...
                "The summary excludes solver caches and checkpoints. Raw accepted MAT export retains supported complete numerical data."]);
            if obj.Controls.ResultTabs.SelectedTab==obj.Controls.ReportTab,obj.resultTabChanged();end
        end
        function record=scientificReport(obj)
            observation=struct();failure=struct();
            if string(obj.Controls.ResultSource.Value)=="history"
                % A previous accepted solution must retain its own time,
                % source identity and outcome. The current failed attempt
                % is a distinct experiment and supplies none of its report.
                record=obj.Controller.LastSuccessfulReport;
                if isempty(fieldnames(record))
                    record=mdemat.application.experiment.scientificReport(obj.displayedResult());
                end
                record.Provenance.ResultSource="history";return;
            end
            if ~isempty(obj.Controller)&&isvalid(obj.Controller)
                observation=obj.Controller.ObservationReport;failure=obj.Controller.Error;
            end
            record=mdemat.application.experiment.scientificReport(obj.displayedResult(), ...
                observation=observation,error=failure);
            record.Provenance.ResultSource=string(obj.Controls.ResultSource.Value);
        end
        function appendReportNode(obj,parent,label,value,path,depth)
            if obj.TreeCount>=1200,return;end
            obj.TreeCount=obj.TreeCount+1;obj.InterfaceStatistics.ReportNodes=obj.InterfaceStatistics.ReportNodes+1;
            data=struct('Path',path,'Loaded',depth<2);data.Value=value;
            node=uitreenode(parent,'Text',char(label),'NodeData',data);
            if depth>=2
                if isstruct(value)&&~isempty(fieldnames(value))||iscell(value)&&~isempty(value)
                    uitreenode(node,'Text','Expand to inspect','NodeData',struct('Placeholder',true));
                end
                return;
            end
            if isstruct(value)&&isscalar(value)
                for key=fieldnames(value).',obj.appendReportNode(node,string(key{1}),value.(key{1}),path+"."+key{1},depth+1);end
            elseif iscell(value)||isstruct(value)
                for index=1:min(numel(value),40)
                    if iscell(value),item=value{index};else,item=value(index);end
                    obj.appendReportNode(node,"("+index+")",item,path+"("+index+")",depth+1);
                end
            end
        end
        function expandReportNode(obj,node)
            data=node.NodeData;
            if ~isstruct(data)||~isfield(data,'Loaded')||data.Loaded,return;end
            delete(node.Children);data.Loaded=true;node.NodeData=data;value=data.Value;
            if isstruct(value)&&isscalar(value)
                for key=reshape(string(fieldnames(value)),1,[])
                    obj.appendReportNode(node,key,value.(key),data.Path+"."+key,2);
                end
            elseif iscell(value)||isstruct(value)
                for index=1:min(numel(value),40)
                    if iscell(value),item=value{index};else,item=value(index);end
                    obj.appendReportNode(node,"("+index+")",item,data.Path+"("+index+")",2);
                end
            end
        end
        function resultTabChanged(obj)
            if obj.Controls.ResultTabs.SelectedTab~=obj.Controls.ReportTab||obj.ReportExpanded,return;end
            obj.ReportExpanded=true;
            obj.InterfaceStatistics.FullReportPreviews=obj.InterfaceStatistics.FullReportPreviews+1;
            obj.Controls.Report.Value=cellstr(mdemat.application.experiment.formatReport(obj.ReportRecord));
        end
        function reportSelected(obj,event)
            nodes=event.SelectedNodes;if isempty(nodes),return;end
            data=nodes(1).NodeData;
            if ~isstruct(data)||~isfield(data,'Value'),return;end
            obj.Controls.Report.Value=cellstr(mdemat.application.experiment.formatReport(data.Value,data.Path));
        end
        function showHelp(obj)
            obj.Controls.Status.Text='See Help for parameter meanings and mathematical constraints. Advanced records follow the original entry contract.';
        end
        function cancelRun(obj)
            if ~isempty(obj.Controller)&&isvalid(obj.Controller),obj.Controller.cancel();end
            if isvalid(obj),obj.refreshRun();end
        end
        function chooseConfiguration(obj,save)
            if save,[name,folder]=uiputfile('*.json','Save experiment configuration');
            else,[name,folder]=uigetfile('*.json','Load experiment configuration');end
            if isequal(name,0),return;end
            if save,obj.perform(@()obj.saveConfiguration(fullfile(folder,name)));
            else,obj.perform(@()obj.loadConfiguration(fullfile(folder,name)));end
        end
        function chooseExport(obj)
            folder=uigetdir(pwd,'Export selected scientific tables');if ~isequal(folder,0),obj.perform(@()obj.exportTables(folder));end
        end
        function chooseReport(obj)
            [name,folder]=uiputfile('*.json','Export scientific experiment report');
            if ~isequal(name,0),obj.perform(@()obj.exportReport(fullfile(folder,name)));end
        end
        function chooseSolutionExport(obj)
            [name,folder]=uiputfile('*.mat','Export raw accepted results');
            if ~isequal(name,0),obj.perform(@()obj.exportSolution(fullfile(folder,name)));end
        end
        function choosePlotExport(obj)
            [name,folder]=uiputfile({'*.png';'*.pdf';'*.svg'},'Export selected result figure');
            if ~isequal(name,0),obj.perform(@()obj.exportPlot(fullfile(folder,name)));end
        end
        function viewChanged(obj)
            if string(obj.Controls.CapturedFrame.Value)~="latest",return;end
            if isempty(obj.Presentation)||isempty(obj.Presentation.Views),return;end
            index=find(string({obj.Presentation.Views.Id})==string(obj.Controls.Views.Value),1);
            if ~isempty(index),obj.Controls.ViewNote.Text=char(obj.Presentation.Views(index).Note);end
        end
        function liveViewChanged(obj)
            id=string(obj.Controls.LiveView.Value);
            if id~="none",obj.selectLiveView(id);end
        end
        function viewAngleChanged(obj)
            if ~isempty(obj.LivePlot)&&isvalid(obj.LivePlot)
                obj.LivePlot.setView(string(obj.Controls.ViewAngle.Value));
                drawnow limitrate
            end
        end
        function scaleModeChanged(obj)
            if ~isempty(obj.LivePlot)&&isvalid(obj.LivePlot)
                obj.LivePlot.setScaleMode(string(obj.Controls.ScaleMode.Value));
                drawnow limitrate
            end
        end
        function [policy,times]=frameSettings(obj,values)
            if nargin<2,values=obj.EffectiveOptions;end
            plan=mdemat.application.experiment.observationPlan(values);
            policy=plan.Mode;times=plan.RequestedTimes;
            validateFrameSettings(policy,times);
        end
        function selectObservationMode(obj,selection)
            obj.requireIdle();base=obj.EffectiveOptions;
            base.plotTimes=[];base.plotInterval=[];
            plan=mdemat.application.experiment.observationPlan(base);
            assert(plan.HasTime,'mdemat:experiment:SteadyObservation','This steady problem has no observation time interval.');
            patch=struct();names=obj.ParameterEditor.Names;
            if ismember("plotTimes",names),patch.plotTimes=[];end
            if ismember("plotInterval",names),patch.plotInterval=[];end
            switch string(selection)
                case "interval"
                    assert(isfield(patch,'plotInterval'),'mdemat:experiment:ObservationMode','This entry does not declare plotInterval.');
                    interval=obj.optionValue("plotInterval",[]);
                    if isempty(interval)||~isnumeric(interval)||~isscalar(interval)||~isfinite(interval)||interval<=0
                        interval=plan.Interval(2)/20;
                        if interval==0,interval=1;end
                    end
                    patch.plotInterval=interval;
                case "times"
                    assert(isfield(patch,'plotTimes'),'mdemat:experiment:ObservationMode','This entry does not declare plotTimes.');
                    times=obj.optionValue("plotTimes",[]);
                    if isempty(times),times=unique(plan.Interval,'stable');end
                    patch.plotTimes=times;
                case "continuous"
                otherwise,error('mdemat:experiment:ObservationMode','Choose a supported output schedule.');
            end
            obj.ParameterEditor.setValues(patch);
        end
        function framePolicyChanged(obj)
            if isempty(obj.Controls)||~isfield(obj.Controls,'FramePolicyNote'),return;end
            try
                plan=mdemat.application.experiment.observationPlan(obj.EffectiveOptions);
                if plan.HasTime
                    range=sprintf('t in [%.8g, %.8g]',plan.Interval);selection=plan.Selection;
                    setIfChanged(obj.Controls.ObservationMode,'Value',char(selection));
                    count='Accepted steps';if plan.NodeCount>0,count=sprintf('%d times / run',plan.NodeCount);end
                    text='Output timing does not change numerical steps. Rendering resources are in Advanced.';
                    if ~isempty(plan.UnreachedTimes)
                        text=sprintf('%d requested times exceed T and will remain unreached. Rendering resources are in Advanced.',numel(plan.UnreachedTimes));
                    end
                else
                    range='Steady problem: no simulation time interval';count='';text='Rendering resources are in Advanced.';
                end
                snapshot=obj.ParameterEditor.snapshot();
                if any(ismember(string(fieldnames(snapshot.RawDraft)),["finalTime","plotTimes","plotInterval"]))
                    range='Time input needs correction';count='Review inputs';text='The invalid edit is retained. Correct it before running.';
                elseif strlength(obj.ParameterConflict)>0&&any(contains(lower(obj.ParameterConflict),["plottimes","plotinterval","observation","simulation time"]))
                    range='Time settings need correction';count='Review inputs';text=char(obj.ParameterConflict);
                end
                setIfChanged(obj.Controls.TimeInterval,'Text',range);setIfChanged(obj.Controls.ObservationCount,'Text',count);
                setIfChanged(obj.Controls.FramePolicyNote,'Text',text);setIfChanged(obj.Controls.FramePolicyNote,'FontColor',obj.Theme.Muted);
                for name=["ObservationMode","ObservationModeLabel","ObservationCount"]
                    setIfChanged(obj.Controls.(name),'Visible',onOff(plan.HasTime));
                end
            catch failure
                setIfChanged(obj.Controls.TimeInterval,'Text','Time settings need correction');
                setIfChanged(obj.Controls.ObservationCount,'Text','Review inputs');
                setIfChanged(obj.Controls.FramePolicyNote,'Text',failure.message);setIfChanged(obj.Controls.FramePolicyNote,'FontColor',obj.Theme.Zhu);
            end
            nativeRate=isfield(obj.EffectiveOptions,'frameRate')&&isscalar(obj.EffectiveOptions.frameRate)&&isfinite(obj.EffectiveOptions.frameRate);
            fallbackRate=~nativeRate&&isfield(obj.EffectiveOptions,'finalTime');
            setIfChanged(obj.Controls.DisplayRate,'Visible',onOff(fallbackRate));setIfChanged(obj.Controls.DisplayRateLabel,'Visible',onOff(fallbackRate));
            obj.renderSpecificRows();
        end
        function updateCapturedFrames(obj)
            if isempty(obj.Controller)||~isvalid(obj.Controller)|| ...
                    string(obj.Controller.Definition.Id)~=obj.SelectedId,return;end
            frames=obj.Controller.CapturedFrames;count=numel(frames);
            if count==obj.RenderedCapturedCount,return;end
            selected=string(obj.Controls.CapturedFrame.Value);labels=strings(1,count+1);
            labels(1)="Follow latest accepted state";
            for k=1:count
                frame=frames{k};label=sprintf('%d | observation t=%.8g',k,frame.Data.Time);
                if isfield(frame,'Capture')&&~isempty(frame.Capture.RequestedTimes)
                    label=sprintf('%d | requested %s | observed t=%.8g | accepted support t=%.8g',k, ...
                        char(jsonencode(frame.Capture.RequestedTimes)),frame.Data.Time,frame.Capture.AcceptedTime);
                end
                if isfield(frame,'Capture')
                    if isfield(frame.Capture,'Pass')&&~isempty(frame.Capture.Pass)
                        label=string(label)+" | pass "+string(frame.Capture.Pass);
                    end
                    if isfield(frame.Capture,'Method')&&strlength(string(frame.Capture.Method))>0
                        label=string(label)+" | "+string(frame.Capture.Method);
                    end
                end
                labels(k+1)=string(label);
            end
            ids=["latest",string(1:count)];
            if ~ismember(selected,ids),selected="latest";end
            setIfChanged(obj.Controls.CapturedFrame,'Items',cellstr(labels));
            setIfChanged(obj.Controls.CapturedFrame,'ItemsData',cellstr(ids));
            setIfChanged(obj.Controls.CapturedFrame,'Value',char(selected));
            setIfChanged(obj.Controls.CapturedFrame,'Enable',onOff(count>0));
            obj.RenderedCapturedCount=count;
            setIfChanged(obj.Controls.Replay,'Enable',onOff(count>0));
        end
        function toggleReplay(obj)
            obj.ReplayPlaying=~obj.ReplayPlaying;
            if obj.ReplayPlaying
                if obj.PresentedCaptureCount>=numel(obj.Controller.CapturedFrames),obj.PresentedCaptureCount=0;end
                obj.Controls.CapturedFrame.Value='latest';obj.ManualReplay=true;obj.LivePlotDismissed=false;obj.LivePlotClock=[];
                % The existing service clock presents the next snapshot.
                % A synchronous flush here could re-enter that same plot
                % through drawnow before the button callback has returned.
                obj.Controls.Replay.Text='Pause snapshots';
            else
                obj.Controls.Replay.Text='Play snapshots';
            end
        end
        function capturedFrameChanged(obj)
            value=string(obj.Controls.CapturedFrame.Value);
            if value=="latest"
                obj.LivePlotDismissed=false;obj.LiveFrameSequence=0;obj.showFigures();
            else
                obj.showCapturedFrame(str2double(value));
            end
        end
        function renderCapturedFrame(obj,frame)
            if isempty(obj.LivePlot)||~isvalid(obj.LivePlot)
                obj.LivePlot=mdemat.application.experiment.ResultPlot(visible="on");
                obj.LivePlot.setScaleMode(string(obj.Controls.ScaleMode.Value));
            end
            obj.LivePlotDismissed=false;plot=obj.LivePlot;epoch=obj.LivePlotEpoch;
            plot.update(frame,drawMode="flush");
            if ~isvalid(obj)||~isvalid(plot),return;end
            if epoch~=obj.LivePlotEpoch||~isequal(obj.LivePlot,plot),return;end
            plot.setView(string(obj.Controls.ViewAngle.Value));plot.show();
            if ~isvalid(obj)||~isvalid(plot),return;end
            if epoch~=obj.LivePlotEpoch||~isequal(obj.LivePlot,plot),return;end
            label="Retained observation | t="+string(frame.Data.Time)+" | "+string(frame.Title);
            if isfield(frame,'Capture')
                label=label+" | requested "+string(jsonencode(frame.Capture.RequestedTimes))+ ...
                    " | accepted support t="+string(frame.Capture.AcceptedTime);
                if isfield(frame.Capture,'Interpolation')&&frame.Capture.Interpolation
                    label=label+" | linear sampled observation";
                end
                if isfield(frame.Capture,'Pass')&&~isempty(frame.Capture.Pass)
                    label=label+" | pass "+string(frame.Capture.Pass);
                end
                if isfield(frame.Capture,'Method')&&strlength(string(frame.Capture.Method))>0
                    label=label+" | "+string(frame.Capture.Method);
                end
            end
            obj.Controls.ViewNote.Text=char(label);
            obj.Controls.CloseWorkerFigures.Enable='on';
            obj.Controls.ExportPlot.Enable='on';
        end
        function updateLiveViews(obj)
            if isempty(obj.Controller)||~isvalid(obj.Controller)|| ...
                    string(obj.Controller.Definition.Id)~=obj.SelectedId,return;end
            choices=obj.Controller.LiveViews;
            if isempty(choices),return;end
            ids=string({choices.Id});labels=string({choices.Title});
            selected=obj.Controller.RequestedViewId;
            if strlength(selected)==0&&~isempty(fieldnames(obj.Controller.LatestFrame))
                selected=string(obj.Controller.LatestFrame.ViewId);
            end
            if ~ismember(selected,ids),selected=ids(1);end
            setIfChanged(obj.Controls.LiveView,'Items',cellstr(labels));
            setIfChanged(obj.Controls.LiveView,'ItemsData',cellstr(ids));
            setIfChanged(obj.Controls.LiveView,'Value',char(selected));
            setIfChanged(obj.Controls.LiveView,'Enable',onOff(obj.isActive()&&obj.liveFiguresEnabled()));
        end
        function showFigures(obj)
            selection=string(obj.Controls.CapturedFrame.Value);
            if selection~="latest"&&~isempty(obj.Controller)&&isvalid(obj.Controller)
                frames=obj.Controller.CapturedFrames;index=str2double(selection);
                if isfinite(index)&&index>=1&&index<=numel(frames)
                    obj.renderCapturedFrame(frames{index});return;
                end
            end
            if obj.hasCurrentFrame()
                if isempty(obj.LivePlot)||~isvalid(obj.LivePlot)
                    obj.LivePlot=mdemat.application.experiment.ResultPlot(visible="on");
                    obj.LivePlot.setScaleMode(string(obj.Controls.ScaleMode.Value));
                end
                obj.LivePlotDismissed=false;
                packet=obj.Controller.LatestFrame;plot=obj.LivePlot;epoch=obj.LivePlotEpoch;clock=tic;
                try
                    plot.update(packet,drawMode="flush");
                    plot.setView(string(obj.Controls.ViewAngle.Value));
                    if ~isvalid(obj),return;end
                    if epoch~=obj.LivePlotEpoch||~isvalid(plot)||~isequal(obj.LivePlot,plot)
                        obj.recordLivePlotCost(toc(clock),epoch);return;
                    end
                    plot.show();
                    if ~isvalid(obj),return;end
                catch failure
                    if ~isvalid(obj),return;end
                    obj.recordLivePlotCost(toc(clock),epoch);
                    if epoch~=obj.LivePlotEpoch,return;end
                    obj.InterfaceStatistics.LivePlotErrors=obj.InterfaceStatistics.LivePlotErrors+1;
                    rethrow(failure);
                end
                obj.recordLivePlotCost(toc(clock),epoch);
                if epoch~=obj.LivePlotEpoch,return;end
                obj.InterfaceStatistics.LivePlotUpdates=obj.InterfaceStatistics.LivePlotUpdates+1;
                obj.LiveFrameSequence=double(packet.Sequence);
                return;
            end
            result=obj.displayedResult();if isempty(result),return;end
            if ~isempty(obj.Controller)&&obj.Controller.WorkerInfo.Isolated&&obj.Controller.WorkerInfo.HasFigures
                obj.Controller.showWorkerFigures();return;
            end
            showFigureReferences(result.Visualization);
        end
        function closeWorkerFigures(obj)
            obj.releaseLivePlot();obj.LivePlotDismissed=true;
            if ~isempty(obj.Controller)&&isvalid(obj.Controller)&&~obj.isActive()
                obj.Controller.closeWorkerFigures();
            end
            obj.Controls.CloseWorkerFigures.Enable='off';
            obj.Controls.ShowFigures.Enable=onOff(obj.hasCurrentFrame());
            obj.Controls.Status.Text='Live figure closed. Computation and accepted results are retained; use Show live figure to reopen.';
        end
        function startServiceTimer(obj)
            % One UI clock services bounded IPC and coalesced controls. The
            % source probe is slower and does not rebuild unchanged schemas.
            obj.ServiceTimer=timer('Name','MdeMat workbench service', ...
                'ExecutionMode','fixedSpacing','Period',.04,'BusyMode','drop', ...
                'TimerFcn',@(~,~)obj.perform(@()obj.serviceTick()), ...
                'StopFcn',@(source,~)delete(source));
            obj.initializeSourceWatch();obj.LastFullSourceProbe=tic;
            obj.LastSourceProbe=tic;start(obj.ServiceTimer);
        end
        function serviceTick(obj)
            if obj.ServiceBusy||~isgraphics(obj.Figure),return;end
            obj.ServiceBusy=true;guard=onCleanup(@()obj.endServiceTick());
            if obj.WarmupPending&&~obj.Closing&&~obj.isActive()&&~obj.SessionRequired&& ...
                    obj.Page=="experiment"&&strcmp(obj.Figure.Visible,'on')
                obj.prepareWorker();
            end
            obj.updateWorkerStatus();
            if ~isempty(obj.Controller)&&isvalid(obj.Controller)&&obj.isActive()
                obj.Controller.pollWorker();
                if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
                % Consume scientific frames promptly; format ordinary chrome
                % at four Hz instead of rebuilding status text at frame rate.
                obj.updateLivePlot();
                if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
                if isempty(obj.LastProgressRefresh)||toc(obj.LastProgressRefresh)>=.25
                    obj.refreshRun();
                end
                if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
            elseif ~isempty(obj.Controller)&&isvalid(obj.Controller)
                % A terminal frame may arrive inside the previous frame's
                % quiet interval. Present it when due without rerunning the
                % numerical owner or rebuilding a terminal report.
                obj.updateLivePlot();
                if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
            end
            if ~obj.Closing&&(isempty(obj.LastSourceProbe)||toc(obj.LastSourceProbe)>=obj.SourceProbeInterval)
                obj.LastSourceProbe=tic;obj.refreshSource(watchOnly=true);
            end
        end
        function endServiceTick(obj)
            if isvalid(obj),obj.ServiceBusy=false;end
        end
        function updateWorkerStatus(obj,force)
            if nargin<2,force=false;end
            if ~force&&~isempty(obj.LastWorkerProbe)&&toc(obj.LastWorkerProbe)<.25,return;end
            obj.LastWorkerProbe=tic;
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession),obj.WorkerSession.poll();end
            status=obj.workerStatus();label="Worker not started";
            if status.Running
                label=workerPhase(status.State);
                if isfinite(status.PID),label=label+" · PID "+string(status.PID);end
                if status.Ready,label="Worker ready | PID "+string(status.PID);end
            elseif status.State=="FAILED",label="Worker exited; the next run will prepare a new process.";
            end
            setIfChanged(obj.Controls.WorkerState,'Text',char(label));
        end
        function releaseServiceTimer(obj)
            value=obj.ServiceTimer;obj.ServiceTimer=[];
            if isempty(value)||~isvalid(value),return;end
            % A terminal result can close the window from this timer's own
            % callback. Its StopFcn releases the source after the timer's
            % internal dispatch bookkeeping; direct deletion is too early.
            if strcmp(value.Running,'on'),stop(value);
            else,delete(value);end
        end
        function changed=sourceMayHaveChanged(obj,watchOnly)
            if nargin<2,watchOnly=false;end
            if isempty(fieldnames(obj.SourceStatus))||~isfield(obj.SourceStatus,'Snapshot')
                changed=true;return;
            end
            fullDue=isempty(obj.LastFullSourceProbe)||toc(obj.LastFullSourceProbe)>=obj.FullSourceProbeInterval;
            if watchOnly&&~isempty(obj.SourceWatch)
                notified=obj.pollSourceWatch();
                pending=catalogueSourceStamp()~=obj.SourceStatus.Stamp;
                if ~notified&&~fullDue&&~pending&&~obj.sourceDataChanged()
                    changed=false;return;
                end
            end
            root=string(mdemat.utils.environment.toolboxRoot());
            [snapshot,state]=mdemat.application.experiment.sourceFingerprint(root,obj.SourceStatus.Snapshot.Production, ...
                force=watchOnly&&fullDue);
            obj.LastFullSourceProbe=tic;
            if obj.SourceWatchResetNeeded,obj.initializeSourceWatch();end
            changed=snapshot.Stamp~=obj.SourceStatus.Snapshot.Production.Stamp||state.RequiresNewSession;
            if ~changed
                changed=metadataSHA(fullfile(root,'resources','experiments.json'))~=obj.SourceStatus.Snapshot.MetadataSHA256;
            end
            changed=changed||obj.configurationFileChanged(false);
        end
        function initializeSourceWatch(obj)
            % Java owns its platform poller; this window owns and closes the
            % service. No MATLAB timer or application thread is added.
            obj.releaseSourceWatch();obj.SourceWatchResetNeeded=false;obj.SourceWatchFailure="";
            if ~usejava('jvm'),obj.SourceWatchFailure="JVM unavailable; full source scans remain enabled.";return;end
            watch=[];
            try
                root=string(mdemat.utils.environment.toolboxRoot());directories=[root;fullfile(root,"resources")];
                for name=["+mdemat","examples","resources/basis"]
                    folder=fullfile(root,name);if ~isfolder(folder),continue;end
                    listing=dir(fullfile(folder,'**','*'));
                    listing=listing([listing.isdir]&~ismember(string({listing.name}),[".",".."]));
                    directories=[directories;folder;reshape(string(fullfile({listing.folder},{listing.name})),[],1)]; %#ok<AGROW> Three bounded roots.
                end
                directories=unique(directories,'stable');directories=directories(isfolder(directories));
                filesystem=javaMethod('getDefault','java.nio.file.FileSystems');watch=filesystem.newWatchService();
                kinds=javaArray('java.nio.file.WatchEvent$Kind',3);
                kinds(1)=java.nio.file.StandardWatchEventKinds.ENTRY_CREATE;
                kinds(2)=java.nio.file.StandardWatchEventKinds.ENTRY_MODIFY;
                kinds(3)=java.nio.file.StandardWatchEventKinds.ENTRY_DELETE;
                for directory=reshape(directories,1,[])
                    path=javaMethod('get','java.nio.file.Paths',char(directory),javaArray('java.lang.String',0));
                    path.register(watch,kinds);
                end
                obj.SourceWatch=watch;obj.SourceWatchDirectoryCount=numel(directories);
            catch failure
                if ~isempty(watch),try,watch.close();catch,end;end
                obj.SourceWatchFailure="File notifications unavailable; full source scans remain enabled: "+string(failure.identifier);
            end
        end
        function releaseSourceWatch(obj)
            value=obj.SourceWatch;obj.SourceWatch=[];obj.SourceWatchDirectoryCount=0;
            if ~isempty(value)
                try,value.close();catch failure,obj.SourceWatchFailure=string(failure.message);end
            end
        end
        function changed=pollSourceWatch(obj)
            changed=false;
            try
                % Bound event draining during a checkout/event storm. A full
                % scan and fresh registrations cover all remaining events.
                for index=1:128
                    key=obj.SourceWatch.poll();if isempty(key),return;end
                    directory=string(key.watchable().toString());events=key.pollEvents();
                    for position=0:events.size()-1
                        event=events.get(position);kind=string(event.kind().name());
                        if kind=="OVERFLOW"
                            changed=true;obj.SourceWatchResetNeeded=true;continue;
                        end
                        path=fullfile(directory,string(event.context().toString()));
                        if kind=="ENTRY_DELETE"||kind=="ENTRY_CREATE"&&isfolder(path)
                            changed=true;obj.SourceWatchResetNeeded=true;
                        elseif relevantSourceFile(path)
                            changed=true;
                        end
                    end
                    if ~key.reset(),changed=true;obj.SourceWatchResetNeeded=true;end
                end
                changed=true;obj.SourceWatchResetNeeded=true;
            catch failure
                obj.SourceWatchFailure="File notifications failed; source scans remain enabled: "+string(failure.identifier);
                obj.releaseSourceWatch();changed=true;
            end
        end
        function changed=sourceDataChanged(obj)
            % Small data are content-checked even when replacement preserves
            % timestamps and lengths. Native code receives the slower full
            % audit as well as OS change notifications and run-time checks.
            changed=false;root=string(mdemat.utils.environment.toolboxRoot());
            records=obj.SourceStatus.Snapshot.Production.Files;
            for record=reshape(records,1,[])
                if ~endsWith(record.Path,".options.json"),continue;end
                file=fullfile(root,record.Path);details=dir(file);
                if isempty(details)||details.bytes>1024^2||metadataSHA(file)~=record.SHA256
                    changed=true;return;
                end
            end
            changed=metadataSHA(fullfile(root,'resources','experiments.json'))~=obj.SourceStatus.Snapshot.MetadataSHA256|| ...
                obj.configurationFileChanged(false);
        end
        function changed=configurationFileChanged(obj,~)
            changed=false;
            if ~isfield(obj.ConfigurationInfo,'File')||strlength(obj.ConfigurationInfo.File)==0,return;end
            info=dir(obj.ConfigurationInfo.File);
            if isempty(info),changed=true;return;end
            changed=~isequal(obj.ConfigurationFileStat,[info.bytes,info.datenum]);
            if info.bytes>1024^2,changed=true;return;end
            if ~changed,changed=metadataSHA(obj.ConfigurationInfo.File)~=obj.ConfigurationInfo.FileSHA256;end
        end
        function refreshConfigurationFile(obj,force)
            if obj.isActive()
                % The invocation owns a frozen file patch. Updating an idle
                % draft must not cancel or alter that accepted computation.
                obj.Controls.Source.Text='Options file changed | Current run keeps reviewed values; refresh follows completion';
                return;
            end
            if ~force&&obj.hasEditingFocus()
                obj.Controls.Source.Text='Options file changed. Finish the edit or use Refresh source to synchronize.';return;
            end
            try
                parameters=obj.parameters();definition=obj.definition(obj.SelectedId);
                request=mdemat.application.experiment.validateRequest(definition.Id,parameters);
                obj.displayParameters(definition,request.Parameters);obj.ParameterConflict="";
                obj.Controls.Source.Text='Options file refreshed | Explicit overrides retained';
            catch failure
                obj.ParameterConflict="Options file needs correction: "+string(failure.message);
                obj.Controls.Source.Text=char(obj.ParameterConflict);
            end
            obj.framePolicyChanged();obj.applyCapabilities(false);
        end
        function invalidateResultViews(obj)
            obj.ResultRevision=obj.ResultRevision+1;obj.RenderedResultKey="";obj.TableCache=struct();
        end
        function consumed=presentRequestedFrame(obj)
            % Scheduled observations are a lossless presentation queue. FPS
            % delays a frame; it never replaces it with a newer observation.
            consumed=false;
            if isempty(obj.Controller)||~isvalid(obj.Controller)|| ...
                    string(obj.Controller.Definition.Id)~=obj.SelectedId|| ...
                    obj.LivePlotDismissed||(~obj.liveFiguresEnabled()&&~obj.ManualReplay)|| ...
                    strcmp(obj.Figure.Visible,'off')|| ...
                    string(obj.Controls.CapturedFrame.Value)~="latest"
                return;
            end
            frames=obj.Controller.CapturedFrames;
            if isempty(frames),return;end
            consumed=true;
            if ~obj.ReplayPlaying||obj.PresentedCaptureCount>=numel(frames),return;end
            if ~isempty(obj.LivePlotClock)&&toc(obj.LivePlotClock)<obj.LivePlotQuiet,return;end
            if ~isempty(obj.LivePlot)&&isvalid(obj.LivePlot)&&obj.PresentedCaptureCount>0&&~isgraphics(obj.LivePlot.Figure)
                obj.LivePlotDismissed=true;return;
            end
            index=obj.PresentedCaptureCount+1;epoch=obj.LivePlotEpoch;clock=tic;
            try
                obj.renderCapturedFrame(frames{index});
            catch failure
                if ~isvalid(obj),return;end
                obj.recordInterfaceError(failure);
                obj.LivePlotError=string(failure.message);
                obj.InterfaceStatistics.LivePlotErrors=obj.InterfaceStatistics.LivePlotErrors+1;
                obj.ReplayPlaying=false;obj.Controls.Replay.Text='Retry snapshots';
                obj.Controls.ViewNote.Text=char("Snapshot display paused: "+obj.LivePlotError);
                return;
            end
            if ~isvalid(obj)||epoch~=obj.LivePlotEpoch,return;end
            obj.recordLivePlotCost(toc(clock),epoch);obj.PresentedCaptureCount=index;
            obj.InterfaceStatistics.LivePlotUpdates=obj.InterfaceStatistics.LivePlotUpdates+1;
            obj.InterfaceStatistics.RequestedFramesPresented=obj.PresentedCaptureCount;
            obj.LivePlotError="";
        end
        function updateLivePlot(obj)
            if obj.presentRequestedFrame(),return;end
            if isempty(obj.Controller)||~isvalid(obj.Controller)|| ...
                    string(obj.Controller.Definition.Id)~=obj.SelectedId||obj.LivePlotDismissed|| ...
                    string(obj.Controls.CapturedFrame.Value)~="latest"|| ...
                    ~obj.liveFiguresEnabled()||obj.Controller.FrameSequence<=obj.LiveFrameSequence|| ...
                    strcmp(obj.Figure.Visible,'off')
                return;
            end
            % Cold Figure setup is recorded separately. Warm pacing follows
            % the user's frame-rate ceiling and rendering work budget.
            terminal=~ismember(obj.Controller.State,["QUEUED","RUNNING"]);
            if ~terminal&&~isempty(obj.LivePlotClock)&&toc(obj.LivePlotClock)<obj.LivePlotQuiet,return;end
            packet=obj.Controller.LatestFrame;
            if isempty(fieldnames(packet)),return;end
            if isfield(packet,'SelectionSequence')&&packet.SelectionSequence<obj.Controller.ViewRequestSequence,return;end
            if ~isempty(obj.LivePlot)&&isvalid(obj.LivePlot)&&obj.LiveFrameSequence>0&&~isgraphics(obj.LivePlot.Figure)
                obj.LivePlotDismissed=true;return;
            end
            if isempty(obj.LivePlot)||~isvalid(obj.LivePlot)
                obj.LivePlot=mdemat.application.experiment.ResultPlot(visible="on");
                obj.LivePlot.setScaleMode(string(obj.Controls.ScaleMode.Value));
            end
            plot=obj.LivePlot;epoch=obj.LivePlotEpoch;clock=tic;
            try
                mode="limitrate";if terminal,mode="flush";end
                plot.update(packet,drawMode=mode);
                plot.setView(string(obj.Controls.ViewAngle.Value));
            catch failure
                if ~isvalid(obj),return;end
                obj.recordLivePlotCost(toc(clock),epoch);
                if epoch~=obj.LivePlotEpoch,return;end
                obj.LivePlotError=string(failure.identifier)+": "+string(failure.message);
                obj.InterfaceStatistics.LivePlotErrors=obj.InterfaceStatistics.LivePlotErrors+1;
                obj.recordInterfaceError(failure);
                obj.Controls.ViewNote.Text=char("Live view could not update: "+obj.LivePlotError+ ...
                    ". Computation continues. Adjust the display budget or plot the accepted result after completion.");
                % Consume a failed observer once instead of retrying its
                % expensive failure on every numerical/UI service tick.
                obj.LiveFrameSequence=double(packet.Sequence);return;
            end
            if ~isvalid(obj),return;end
            obj.recordLivePlotCost(toc(clock),epoch);
            if epoch~=obj.LivePlotEpoch||~isvalid(plot)||~isequal(obj.LivePlot,plot),return;end
            obj.InterfaceStatistics.LivePlotUpdates=obj.InterfaceStatistics.LivePlotUpdates+1;
            obj.LivePlotError="";
            obj.InterfaceStatistics.LiveFramesCoalesced=obj.InterfaceStatistics.LiveFramesCoalesced+ ...
                max(0,double(packet.Sequence)-obj.LiveFrameSequence-1);
            obj.LiveRateUpdates=obj.LiveRateUpdates+1;
            if isempty(obj.LiveRateClock),obj.LiveRateClock=tic;
            else,obj.InterfaceStatistics.LiveFramesPerSecond=(obj.LiveRateUpdates-1)/max(toc(obj.LiveRateClock),eps);end
            setIfChanged(obj.Controls.CloseWorkerFigures,'Enable','on');
            label=sprintf('Displayed %d frames | %.1f FPS (requested maximum %.1f)', ...
                obj.LiveRateUpdates,obj.InterfaceStatistics.LiveFramesPerSecond,obj.displayFrameRate());
            setIfChanged(obj.Controls.ViewNote,'Text',char(string(label)+" · "+string(packet.Title)+" · "+string(packet.Note)));
            obj.LiveFrameSequence=double(packet.Sequence);
        end
        function recordLivePlotCost(obj,seconds,epoch)
            obj.InterfaceStatistics.LivePlotSeconds=obj.InterfaceStatistics.LivePlotSeconds+seconds;
            if epoch~=obj.LivePlotEpoch,return;end
            obj.LivePlotPacing=mdemat.utils.visual.framePacing(seconds, ...
                1/obj.displayFrameRate(),obj.Controls.VisualBudget.Value/100,obj.LivePlotPacing);
            obj.LivePlotQuiet=obj.LivePlotPacing.QuietSeconds;obj.LivePlotClock=tic;
            obj.InterfaceStatistics.LatestQuietSeconds=obj.LivePlotQuiet;
        end
        function releaseLivePlot(obj)
            value=obj.LivePlot;obj.LivePlot=[];
            if ~isempty(value)&&isvalid(value),delete(value);end
        end
        function releaseWorkerSession(obj)
            obj.WarmupPending=false;
            value=obj.WorkerSession;obj.WorkerSession=[];
            if ~isempty(value)&&isvalid(value),value.close();end
        end
        function ensureWorkerSession(obj)
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession),obj.WorkerSession.poll();end
            if ~isempty(obj.WorkerSession)&&isvalid(obj.WorkerSession)&& ...
                    (obj.WorkerSession.Closed||ismember(obj.WorkerSession.State,["FAILED","RESTART_REQUIRED","STOPPED"]))&& ...
                    strlength(obj.WorkerSession.Directory)>0
                % Release an old directory before replacing a dead process;
                % STARTING and IDLE living sessions are retained unchanged.
                obj.releaseWorkerSession();
            end
            if isempty(obj.WorkerSession)||~isvalid(obj.WorkerSession)
                obj.WorkerSession=mdemat.application.experiment.WorkerSession( ...
                    workerThreads=obj.Controls.WorkerThreads.Value);
            end
        end
        function updateCategories(obj)
            visible=obj.browsableCatalog();families=unique(string({visible.Family}),'stable');
            if isempty(families),obj.Controls.Run.Enable='off';obj.Controls.Enter.Enable='off';return;end
            buttons=obj.Controls.CategoryButtons;
            ids=strings(size(buttons));for k=1:numel(buttons),ids(k)=string(buttons(k).UserData);end
            % Source changes usually affect one default, not navigation.
            % Preserve web component/focus identity; do not destroy buttons
            % while MATLAB may still have a queued client focus request.
            for k=1:numel(buttons),buttons(k).Enable=onOff(ismember(ids(k),families));end
            labels=strings(size(families));
            for index=1:numel(families)
                family=families(index);entries=visible(string({visible.Family})==family);
                labels(index)=fieldText(entries(1),'FamilyTitle',family);
                noun="problems";if numel(entries)==1,noun="problem";end
                position=find(ids==family,1);text=char(labels(index)+"  ·  "+numel(entries)+" "+noun);
                if isempty(position)
                    button=uibutton(obj.Controls.CategoriesGrid,'Text',text, ...
                        'FontSize',16,'FontWeight','bold','BackgroundColor',obj.Theme.QingWash, ...
                        'FontColor',obj.Theme.Qing,'FontName',obj.Theme.HeadingFont, ...
                        'ButtonPushedFcn',@(~,~)obj.perform(@()obj.chooseFamily(family)));
                    button.UserData=family;obj.Controls.CategoryButtons(end+1)=button;
                elseif ~strcmp(buttons(position).Text,text)
                    buttons(position).Text=text;
                end
            end
            if ~isequal(string(obj.Controls.Family.Items),reshape(labels,1,[]))|| ...
                    ~isequal(string(obj.Controls.Family.ItemsData),reshape(families,1,[]))
                obj.Controls.Family.Items=cellstr(labels);obj.Controls.Family.ItemsData=cellstr(families);
            end
            value=obj.BrowsingFamily;if ~ismember(value,families),value=families(1);end
            obj.Controls.Family.Value=char(value);
        end
        function endSourceRefresh(obj),if isvalid(obj),obj.SourceRefreshing=false;end;end
        function markParametersReviewed(obj)
            if ~obj.SessionRequired&&isempty(obj.SourceStatus.Diagnostics)
                obj.Controls.Source.Text='Source and parameters reviewed | Synchronizes while idle';
                obj.Controls.Source.Tooltip=char("Reviewed source identity: "+obj.SourceStatus.Stamp);
            end
        end
        function active=isActive(obj)
            active=~isempty(obj.Controller)&&isvalid(obj.Controller)&&ismember(obj.Controller.State,["QUEUED","RUNNING"]);
        end
        function value=hasCurrentFrame(obj)
            value=~isempty(obj.Controller)&&isvalid(obj.Controller)&& ...
                string(obj.Controller.Definition.Id)==obj.SelectedId&& ...
                isprop(obj.Controller,'LatestFrame')&&~isempty(fieldnames(obj.Controller.LatestFrame));
            if value&&isfield(obj.Controller.LatestFrame,'SelectionSequence')
                value=obj.Controller.LatestFrame.SelectionSequence>=obj.Controller.ViewRequestSequence;
            end
        end
        function value=hasEditingFocus(obj)
            current=obj.Figure.CurrentObject;
            value=~isempty(current)&&isgraphics(current)&& ...
                (isa(current,'matlab.ui.control.EditField')||isa(current,'matlab.ui.control.NumericEditField')|| ...
                isa(current,'matlab.ui.control.TextArea')&&strcmp(current.Editable,'on'));
        end
        function definition=definition(obj,id)
            index=find(string({obj.Catalog.Id})==string(id),1);
            if isempty(index),error('mdemat:experiment:UnknownExample','Unknown example %s.',string(id));end
            definition=obj.Catalog(index);
        end
        function catalog=browsableCatalog(obj)
            catalog=obj.Catalog;
            if isfield(catalog,'BrowserVisible'),catalog=catalog([catalog.BrowserVisible]&string({catalog.Id})==string({catalog.CanonicalId}));end
        end
        function perform(obj,operation)
            if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
            try
                operation();
            catch failure
                if ~isvalid(obj)||~isgraphics(obj.Figure),return;end
                obj.recordInterfaceError(failure);
                obj.Controls.Status.Text=['Input or execution error: ',failure.message];
                obj.Controls.Log.Value=cellstr(splitlines(string(getReport(failure,'extended','hyperlinks','off'))));
            end
        end
        function recordInterfaceError(obj,failure)
            obj.InterfaceErrors(end+1)=struct('Identifier',string(failure.identifier),'Message',string(failure.message), ...
                'Report',string(getReport(failure,'extended','hyperlinks','off')));
            if numel(obj.InterfaceErrors)>100,obj.InterfaceErrors=obj.InterfaceErrors(end-99:end);end
        end
        function requireIdle(obj)
            if ~isempty(obj.Controller)&&isvalid(obj.Controller)&&ismember(obj.Controller.State,["QUEUED","RUNNING"])
                error('mdemat:experiment:Busy','The experiment has not reached a safe termination boundary.');
            end
        end
        function endRefresh(obj),if isvalid(obj),obj.Refreshing=false;end;end
    end
end
function value=onOff(condition)
value='off';if condition,value='on';end
end
function cleanupExport(view,previous)
try
    if isa(view,'mdemat.application.experiment.ResultPlot')
        if isvalid(view),delete(view);end
    elseif ~isempty(view)
        releasePlot(view);
    end
catch failure
    restoreExportFocus(previous);rethrow(failure);
end
restoreExportFocus(previous);
end
function restoreExportFocus(previous)
if isempty(previous),set(groot,'CurrentFigure',[]);
elseif isgraphics(previous,'figure'),set(groot,'CurrentFigure',previous);
end
end
function validateFrameSettings(policy,times)
assert(isscalar(policy)&&~ismissing(policy)&&ismember(policy,["realtime","timeNodes"]), ...
    'mdemat:experiment:FramePolicy','Capture policy must be realtime or timeNodes.');
assert(isa(times,'double')&&isreal(times)&&(isempty(times)||isvector(times))&& ...
    numel(times)<=512&&all(isfinite(times))&&all(times>=0)&&all(diff(times(:))>0), ...
    'mdemat:experiment:FrameTimes','Requested times must be a JSON array of at most 512 increasing, unique, finite, nonnegative numbers.');
assert(policy~="timeNodes"||~isempty(times),'mdemat:experiment:FrameTimes', ...
    'Enter at least one requested numerical time before selecting time-node capture.');
end
function label=workerPhase(phase)
labels=struct('WorkerStartup','Starting worker for the first time','WorkerQueued','Reusable worker received the task', ...
    'WorkerPreparation','Verifying source and preparing the numerical task','STARTING','Preparing worker', ...
    'RUNNING','Worker running','IDLE','Worker ready','STOPPING','Waiting for safe exit', ...
    'RESTART_REQUIRED','Source changed; a new session is required');
label=phase;if isfield(labels,phase),label=string(labels.(phase));end
end
function value=messageText(items)
items=reshape(string(items),[],1);value="";
if isempty(items),return;end
items(ismissing(items))="(description unavailable)";value=join(items,newline);
end
function value=fieldText(record,name,fallback)
value=string(fallback);if isfield(record,name),value=string(record.(name));end
end
function showFigureReferences(value)
% Only declared visualization containers are traversed; numerical objects
% remain opaque. Revealing a reference never transfers figure ownership.
if isa(value,'mdemat.utils.visual.Visualizer')
    for index=1:numel(value)
        if isvalid(value(index)),showFigureReferences(value(index).FigureHandles);end
    end
elseif isstruct(value)
    fields=fieldnames(value);
    for index=1:numel(value)
        for key=fields.',showFigureReferences(value(index).(key{1}));end
    end
elseif iscell(value)
    for index=1:numel(value),showFigureReferences(value{index});end
elseif isnumeric(value)||isa(value,'matlab.ui.Figure')||isa(value,'matlab.graphics.Graphics')
    for index=1:numel(value)
        if isgraphics(value(index),'figure'),value(index).Visible='on';figure(value(index));end
    end
end
end
function releasePlot(view)
if isfield(view,'Owner')&&isa(view.Owner,'mdemat.application.experiment.ResultPlot')
    if isvalid(view.Owner),delete(view.Owner);end
    return;
end
if isfield(view,'Session')&&~isempty(view.Session)&&isa(view.Session,'mdemat.utils.visual.Visualizer')
    if isvalid(view.Session),view.Session.finalize();end
end
if isfield(view,'Figures')
    figures=view.Figures;delete(figures(isgraphics(figures)));
end
end

function setIfChanged(control,property,value)
current=control.(property);
if (ischar(value)||isstring(value))&& ...
        (ischar(current)||isstring(current)||isa(current,'matlab.lang.OnOffSwitchState'))
    same=isequaln(string(current),string(value));
else
    same=isequaln(current,value);
end
if ~same,control.(property)=value;end
end

function value=metadataSHA(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:experiment:SourceRead','Cannot read experiment metadata.');
guard=onCleanup(@()fclose(stream));
bytes=fread(stream,Inf,'*uint8');
algorithm=java.security.MessageDigest.getInstance('SHA-256');algorithm.update(uint8(bytes));
value=string(reshape(lower(dec2hex(typecast(algorithm.digest(),'uint8'),2)).',1,[]));
end

function parameters=normalizedExplicit(parameters,effective)
% Keep caller presence; normalization never materializes omitted defaults.
for name=fieldnames(parameters).',parameters.(name{1})=effective.(name{1});end
end

function yes=relevantSourceFile(path)
path=lower(replace(string(path),'\','/'));
yes=endsWith(path,[".m",".c",".cpp",".p",".options.json","/config.txt","/experiments.json"])|| ...
    ~isempty(regexp(char(path),'\.mex[^.]*$','once'))||contains(path,"/resources/basis/")&&endsWith(path,".mat");
end

function yes=patchMatches(patch,values)
yes=true;
for name=reshape(string(fieldnames(patch)),1,[])
    if ~isfield(values,name),yes=false;return;end
    a=patch.(name);b=values.(name);
    if (ischar(a)||isstring(a)&&isscalar(a))&&(ischar(b)||isstring(b)&&isscalar(b))
        match=isequaln(string(a),string(b));
    else,match=isequaln(a,b);end
    if ~match,yes=false;return;end
end
end
function label=studyKindLabel(kind)
switch string(kind)
    case "simulation",label="Simulation";
    case "space",label="Spatial refinement";
    case "time",label="Time refinement";
    case "joint",label="Joint space-time refinement";
    case "accuracy",label="Accuracy study";
    case "boundary",label="Boundary validation";
    case "benchmark",label="Performance benchmark";
    case "reference",label="Reference comparison";
    case "regime",label="Asymptotic regime";
    case "utility",label="Data utility";
    otherwise,label=string(kind);
end
end
