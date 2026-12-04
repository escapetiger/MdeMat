classdef MolScheme < mdemat.custom.execution.OdeScheme
    %MOLSCHEME Execute the numerical lifecycle with optional value observations.
    %   Numerical state/history belongs to the scheme and ODE integrator.
    %   Tools receive only sampled values; plotting is optional and never
    %   supplies a required numerical input. Checkpoints use accepted steps.
    properties (Dependent)
        ShouldCheckpointing
    end
    properties (Access = private)
        PreviousPlot = struct()
        PreviousPlotTime = []
        PlotCursor = 1
        FigureFrame = 0
        LastRealtimeFrame = []
        SamplingInterval = []
        SamplingCount = []
        SkipInitialCheckpoint = false
        WrittenCheckpointTimes = []
        CheckpointInitialTime = 0
        CheckpointResumed = false
        ForceAcceptedFrame = false
    end
    methods
        function obj = MolScheme(varargin)
            obj@mdemat.custom.execution.OdeScheme(varargin{:});
            obj.completeConstruction('mdemat.custom.execution.MolScheme');
        end

        function [state, report] = run(obj, state, options)
            arguments
                obj mdemat.custom.execution.MolScheme
                state mdemat.custom.execution.SpatialState
                options.resume (1,1) logical = false
            end
            runGuard = obj.executionScope(); %#ok<NASGU>
            obj.prepareObservers(false);
            control=mdemat.common.execution.currentControl();session=obj.getObserver('visualizer');
            if ~isempty(control),control.addVisualization('InterpolationPolicy',"linearSamples");end
            if ~isempty(control)&&~isempty(session),control.addVisualization('Solution',session);end
            timer = obj.getObserver('timer');
            timer.reset();
            obj.PreviousPlot = struct(); obj.PreviousPlotTime = [];
            obj.PlotCursor = 1; obj.FigureFrame = 0;
            obj.LastRealtimeFrame = [];
            obj.SamplingInterval = []; obj.SamplingCount = [];
            obj.SkipInitialCheckpoint = options.resume; obj.WrittenCheckpointTimes = [];
            if ~options.resume, obj.TDisc.reset(); end
            obj.CheckpointInitialTime = obj.TDisc.Time.Now; obj.CheckpointResumed = options.resume;
            tracker = obj.runtimeReporter(obj.Observation.Runtime, ...
                initialTime=obj.TDisc.Time.Now, finalTime=obj.TDisc.Time.Final, ...
                integrator=class(obj.TDisc));
            try
                [state,execution]=evolveScheme(obj,state,resume=options.resume,reset=false, ...
                    timer=timer,tracker=tracker,onPrepared=@prepared,onAccepted=@accepted);
                report=completeRun(obj,tracker,timer,state,execution.Execution.Status);
            catch failure
                if mdemat.common.execution.isStopped(failure)
                    control=mdemat.common.execution.currentControl();
                    if ~isempty(control)&&control.HasAcceptedResult&&isequal(control.Time,obj.TDisc.Time.Now)
                        obj.ForceAcceptedFrame=true;
                        try,timed(timer,'Visualization',@()obj.plot(state));
                        catch observationFailure
                            control.noteObservation(observationFailure);
                        end
                        obj.ForceAcceptedFrame=false;
                    end
                    report=completeRun(obj,tracker,timer,state,'PARTIAL');
                    control=mdemat.common.execution.currentControl();
                    if ~isempty(control),control.recordProcess(report,state);end
                else
                    completeRun(obj,tracker,timer,state,'FAILED',failure);
                end
                rethrow(failure);
            end

            function prepared(value)
                tracker.phase('Visualization');
                timed(timer,'Visualization',@()obj.plot(value));
                obj.SkipInitialCheckpoint=false;
                tracker.phase('Checkpoint');
                if ~options.resume&&obj.checkpointAt(obj.TDisc.Time.Now),obj.saveCkptState(value);end
            end
            function accepted(value,event)
                % The delegated clock is already committed and checked by
                % common.execution before any frame or checkpoint is made.
                obj.SamplingInterval=event.Interval;obj.SamplingCount=event.PreviousCount;
                sampleGuard=onCleanup(@()obj.clearSamplingInterval());
                tracker.phase('Visualization');
                timed(timer,'Visualization',@()obj.plot(value));
                clear sampleGuard
                tracker.phase('Checkpoint');
                if obj.checkpointAt(obj.TDisc.Time.Now),obj.saveCkptState(value);end
            end
        end

        function saveCheckpoint(obj, filename, state, options)
            %SAVECHECKPOINT Persist an accepted state and complete ODE history.
            arguments
                obj mdemat.custom.execution.MolScheme
                filename {mustBeTextScalar}
                state mdemat.custom.execution.SpatialState
                options.overwrite (1,1) logical = false
                options.createDirectory (1,1) logical = false
                options.omitCallbacks (1,1) logical = false
            end
            record = struct('format','mdemat.molCheckpoint','schemaVersion',2, ...
                'phase','completed-step','scheme',class(obj), ...
                'state',state.snapshot(omitCallbacks=options.omitCallbacks), ...
                'integrator',obj.TDisc.snapshot(), ...
                'configuration',obj.modelIdentity());
            mdemat.utils.io.writeRecord(filename,record,overwrite=options.overwrite, ...
                createDirectory=options.createDirectory);
        end

        function state = loadCkptState(obj, filename, prototype, options)
            %LOADCKPTSTATE Validate everything before committing restored history.
            arguments
                obj mdemat.custom.execution.MolScheme
                filename {mustBeTextScalar}
                prototype mdemat.custom.execution.SpatialState
                options.callbacks (1,1) struct = struct()
            end
            obj.assertIdle('load an ODE checkpoint');
            record = mdemat.custom.execution.readCheckpoint(filename);
            expected=obj.modelIdentity();
            saved=mdemat.internal.checkpoint.normalizeCheckpointConfiguration(record.configuration,modelKeys=fieldnames(expected.values));
            if ~strcmp(record.scheme,class(obj)) || ~isequaln(saved,expected)
                error('mdemat:persistence:InvalidCheckpoint', ...
                    'The checkpoint numerical model or explicit callback slots differ.');
            end
            state = obj.prepareCheckpointState(prototype.copy());
            state.restoreSnapshot(record.state,callbacks=options.callbacks,restoreSpaces=true);
            if isfield(record.integrator,'time')
                horizon=record.integrator.time;
            elseif isfield(record.integrator,'timeline')
                horizon=struct('Initial',0,'Final',record.integrator.timeline.Final);
            else
                error('mdemat:persistence:InvalidCheckpoint','The checkpoint requires an accepted workspace clock.');
            end
            if ~isstruct(horizon)||~isscalar(horizon)||~all(isfield(horizon,{'Initial','Final'}))|| ...
                    horizon.Initial~=obj.TDisc.Time.Initial||horizon.Final~=obj.TDisc.Time.Final
                error('mdemat:persistence:InvalidCheckpoint','The ODE method/horizon differs.');
            end
            % The already selected actual method/tree is the trusted prototype.
            % Its mathematical codec validates identity and rolls back failures.
            obj.TDisc.restore(record.integrator);
            state.bindTimeSource(@()obj.TDisc.Time.Now);
        end

        function [state,tables,report] = converge(obj,state)
            [state,tables,report] = mdemat.custom.execution.runConvergence(obj,state,@(value) obj.runStudyLevel(value));
        end

        function fields = samplePlotFields(obj,state,plan)
            fields = mdemat.common.fem.sampleFields( ...
                state.XDisc,state.Dofs,obj.Observation.Plot.Components,plan);
        end

        function fields = samplePlotReferences(obj,state,plan,time)
            fields = mdemat.custom.execution.plotReferenceFields(state.XDisc, ...
                obj.Observation.Plot.Exacts,obj.Observation.Plot.Components,plan,time);
        end

        function tf = get.ShouldCheckpointing(obj)
            tf = obj.checkpointAt(obj.TDisc.Time.Next);
        end
    end
    methods
        function report = checkpointSummary(obj)
            requested = obj.Config.ckptTimeStamps;
            past = requested(reachedTimes(requested,obj.TDisc.Time.Now));
            skipped = [];
            if obj.CheckpointResumed
                skipped = past(reachedTimes(past,obj.CheckpointInitialTime));
                past = setdiff(past,skipped,'stable');
            end
            missed = past(~arrayfun(@(time) any(sameTimes(obj.WrittenCheckpointTimes,time)),past));
            report = struct('Policy','accepted-step-only; requested times do not alter numerical steps', ...
                'RequestedTimes',requested,'WrittenTimes',obj.WrittenCheckpointTimes, ...
                'SkippedRestoredTimes',skipped,'MissedTimes',missed);
        end
    end
    methods (Access = protected)
        function keys=nonModelConfigurationKeys(obj)
            keys=[nonModelConfigurationKeys@mdemat.custom.execution.OdeScheme(obj),{'saveAsRef','ckptTimeStamps','ckptDir','ckptOverwrite','ckptPrefix','ckptPostfix','ckptStateName','ckptFigureName','ckptFigureFormat'}];
        end

        function state=prepareCheckpointState(~,state)
            % Derive declarative layout from the verified model, without IC,
            % accepted data/history, temporal restore or numerical assembly.
        end

        function obj = setup(obj)
            setup@mdemat.custom.execution.OdeScheme(obj);
            mdemat.custom.execution.defineStudyInputs(obj,'spatial');
            obj.addConfig('dt',default=[],validator=@(x) isempty(x) || ...
                (isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>0));
            obj.addConfig('cfl',default=[],validator=@(x) isempty(x) || ...
                (isnumeric(x)&&isreal(x)&&isscalar(x)&&isfinite(x)&&x>0));
            obj.addConfig('ckptTimeStamps',default=[],validator=@(x) isempty(x) || ...
                (isnumeric(x)&&isreal(x)&&isvector(x)&&all(isfinite(x)&x>=0)));
            obj.addConfig('ckptDir',default='ckpts',validator=@isText);
            obj.addConfig('ckptOverwrite',default=false,validator=@(x) islogical(x)&&isscalar(x));
            obj.addConfig('ckptPrefix',default='ckpt',validator=@isText);
            obj.addConfig('ckptPostfix',default='',validator=@isText);
            obj.addConfig('ckptStateName',default='state',validator=@isText);
            obj.addConfig('ckptFigureName',default='figure',validator=@isText);
            obj.addConfig('ckptFigureFormat',default='pdf',validator=@isText);
        end

        function obj = configure(obj)
            configure@mdemat.custom.execution.OdeScheme(obj);
            if isempty(obj.Config.cfl) && isempty(obj.Config.dt)
                error('mdemat:internal:execution:MolScheme:InvalidInput', ...
                    'Specify a positive finite dt or cfl.');
            end
        end

        function obj = plot(obj,state)
            options = obj.Observation.Plot;
            if isempty(options.Modes) || isempty(options.PointsPerDimension) || ...
                    any(options.PointsPerDimension<=0), return; end
            session = obj.getObserver('visualizer');
            if isempty(session)||~isvalid(session)||session.Status=="finalized",return;end
            currentTime = obj.TDisc.Time.Next;
            times = options.Times;
            checkpoint=obj.ShouldCheckpointing&&~obj.SkipInitialCheckpoint;
            % Only the committed endpoint is final. A tolerance here would
            % force an extra frame just before a tiny final accepted step.
            final=currentTime>=obj.TDisc.Time.Final||obj.ForceAcceptedFrame;
            custom=false;
            for layout=session.Layouts
                custom=custom||any(~cellfun(@isempty,{layout.Panels.RenderFn}));
            end
            % Real-time pictures are observations, not numerical steps. Gate
            % before sampling; explicit scientific times and checkpoint/final
            % frames always retain their original complete rendering policy.
            % An explicitly supplied callback retains its accepted-step
            % execution semantics; it is never guessed to be a pure artist.
            if isempty(times)&&~custom&&~isempty(obj.LastRealtimeFrame)&&~checkpoint&&~final&& ...
                    isfinite(options.MaxFrameRate)&&toc(obj.LastRealtimeFrame)<1/double(options.MaxFrameRate)
                return
            end
            current = mdemat.custom.execution.sampleObservation(obj,state,currentTime);
            if isempty(obj.PreviousPlotTime)
                previous = current; previousTime = currentTime;
            else
                previous = obj.PreviousPlot; previousTime = obj.PreviousPlotTime;
            end
            renderedCurrent=false;
            if isempty(times)
                obj.renderFrame(session,current,currentTime,options.Title);
                renderedCurrent=true;
            else
                if ~isnumeric(times)||~isvector(times)||any(~isfinite(times))||any(diff(times)<=0)
                    error('mdemat:execution:MolScheme:ObservationTimes', ...
                        'Observation times must be a strictly increasing finite vector.');
                end
                while obj.PlotCursor<=numel(times) && reachedTimes(times(obj.PlotCursor),currentTime)
                    time = times(obj.PlotCursor); obj.PlotCursor = obj.PlotCursor+1;
                    if ~reachedTimes(previousTime,time), continue; end
                    if currentTime>previousTime
                        fraction = min(1,max(0,(time-previousTime)/(currentTime-previousTime)));
                        datasets = interpolateObservation(previous,current,fraction);
                    else
                        datasets = current;
                    end
                    % Accepted numeric frames are already sampled; only the
                    % time-dependent reference needs evaluation here.
                    exact = mdemat.custom.execution.sampleObservation(obj,state,time,false);
                    keys = fieldnames(exact);
                    for key=1:numel(keys)
                        if ismember(string(exact.(keys{key}).Type),["exact","fixed"])
                            datasets.(keys{key})=exact.(keys{key});
                        end
                    end
                    obj.renderFrame(session,datasets,time,options.Title);
                    renderedCurrent=renderedCurrent||sameTimes(time,currentTime);
                end
            end
            obj.PreviousPlot=current; obj.PreviousPlotTime=currentTime;
            if obj.ForceAcceptedFrame&&~renderedCurrent
                obj.renderFrame(session,current,currentTime,options.Title);renderedCurrent=true;
            end
            if checkpoint
                if ~renderedCurrent,obj.renderFrame(session,current,currentTime,options.Title);end
                handles=session.FigureHandles; keys=fieldnames(handles);
                for key=1:numel(keys)
                    obj.saveCkptFigure(handles.(keys{key}),keys{key});
                end
            end
        end

        function obj = saveCkptState(obj,state)
            step = obj.TDisc.Time.Count-1;
            suffix = sprintf('step%09d',step);
            if ~isempty(obj.Config.ckptPostfix), suffix=[char(obj.Config.ckptPostfix),'_',suffix]; end
            name=sprintf('%s_%s_%s.mat',obj.Config.ckptPrefix,obj.Config.ckptStateName,suffix);
            obj.saveCheckpoint(fullfile(obj.Config.ckptDir,name),state, ...
                overwrite=obj.Config.ckptOverwrite,createDirectory=true,omitCallbacks=true);
            obj.WrittenCheckpointTimes(end+1) = obj.TDisc.Time.Now;
        end

        function obj = saveCkptFigure(obj,fig,layoutName)
            if nargin<3,layoutName='profile';end
            suffix=sprintf('step%09d_frame%09d_%s',obj.TDisc.Time.Count-1,obj.FigureFrame,layoutName);
            if ~isempty(obj.Config.ckptPostfix),suffix=[char(obj.Config.ckptPostfix),'_',suffix];end
            name=sprintf('%s_%s_%s.%s',obj.Config.ckptPrefix,obj.Config.ckptFigureName, ...
                suffix,obj.Config.ckptFigureFormat);
            destination=fullfile(obj.Config.ckptDir,name);
            if isfile(destination)&&~obj.Config.ckptOverwrite
                error('mdemat:io:FileExists','Refusing to overwrite %s.',destination);
            end
            if ~isfolder(obj.Config.ckptDir)
                [ok,message]=mkdir(obj.Config.ckptDir);
                if ~ok,error('mdemat:io:WriteFailed','%s',message);end
            end
            exportgraphics(fig,destination,'ContentType','vector');
        end

        function [V0, n0] = precompute(obj, space, dofs, options)
            % TIMEINTERPOLATE Compute temporal interpolation data.
            
            arguments
                obj mdemat.custom.execution.MolScheme
                space mdemat.common.fem.Space
                dofs struct
                options.reconstruct = []
                options.layout (1, 1) struct = struct()
            end
            
            t0 = obj.TDisc.Time.Now;
            t1 = obj.TDisc.Time.Next;
            count = obj.TDisc.Time.Count;
            if ~isempty(obj.SamplingInterval)
                t0 = obj.SamplingInterval(1); t1 = obj.SamplingInterval(2);
                count = obj.SamplingCount;
            end
            
            if t1 <= t0
                V0 = [];
                n0 = 0;
                return;
            end
            
            n0 = min([obj.TDisc.NSteps, ...
                count, size(obj.TDisc.U0, 2)]);
            if isempty(options.reconstruct)
                if ~isequal(sort(fieldnames(options.layout)), {'Names'; 'Shapes'})
                    error('mdemat:execution:HistoryLayout', ...
                        'Supply an explicit blockLayout or a model reconstruction callback.');
                end
                layout = mdemat.data.index.blockLayout(options.layout.Names, options.layout.Shapes);
                for k = 1:numel(layout.Names)
                    name = layout.Names(k);
                    if ~isfield(dofs, name) || ~isequal(size(dofs.(name)), layout.Shapes{k}) || ...
                            (~isempty(dofs.(name)) && size(dofs.(name), 1) ~= space.NGlobalDofs)
                        error('mdemat:execution:HistoryLayout', ...
                            'Selected coefficient fields and shapes must match the declared layout.');
                    end
                end
            end
            V0 = cell(1, n0);
            for i = 1:n0
                % Rows are RK stages, columns are accepted-state history.
                if ~isempty(options.reconstruct)
                    V0{i} = options.reconstruct(obj.TDisc.U0{1, i});
                    continue;
                end
                packed = obj.TDisc.U0{1, i};
                V0{i} = struct();
                offset = 0;
                for j = 1:numel(layout.Names)
                    dofName = layout.Names(j);
                    count = prod(layout.Shapes{j});
                    indices = offset+(1:count);
                    offset = offset + count;
                    if offset > numel(packed)
                        error('mdemat:execution:HistoryLayout', 'Packed history is shorter than its layout.');
                    end
                    if ~isfield(obj.Observation.Plot.Components, dofName) || ...
                            isempty(obj.Observation.Plot.Components.(dofName))
                        continue;
                    end
                    V0{i}.(dofName) = reshape(packed(indices), layout.Shapes{j});
                end
                if offset ~= numel(packed)
                    error('mdemat:execution:HistoryLayout', 'Packed history length differs from its layout.');
                end
            end
        end
    end
    methods (Access = private)
        function clearSamplingInterval(obj)
            obj.SamplingInterval = []; obj.SamplingCount = [];
        end
        function tf = checkpointAt(obj,time)
            stamps=obj.Config.ckptTimeStamps;
            tf=~isempty(stamps)&&any(sameTimes(stamps,time));
        end
        function renderFrame(obj,session,datasets,time,titleText)
            % Bind to this requested frame, not to a later supporting
            % endpoint that may have a terminal-only numerical reference.
            obj.bindGeneratedLayouts(session,configurePlotLayouts(obj,datasets));
            if ~session.IsEnabled,return;end
            session.render(datasets,time=time,title=titleText);
            obj.FigureFrame=obj.FigureFrame+1;
            obj.LastRealtimeFrame=tic;
        end
    end
end

function yes=reachedTimes(requested,time)
% Relative clock arithmetic must never consume a positive request at zero.
tolerance=32*eps(max(abs(requested),abs(time)));
yes=requested<=time|(time>0&requested>0&requested-time<=tolerance);
end
function yes=sameTimes(requested,time)
tolerance=32*eps(max(abs(requested),abs(time)));
yes=requested==time|(time>0&requested>0&abs(requested-time)<=tolerance);
end
function output = timed(timer,name,operation)
[~,interval]=timer.start(record=name);
guard=onCleanup(@()timer.cancel(interval));
output=operation();
timer.stop(interval=interval);
end
function tf = isText(value)
tf=(ischar(value)&&(isrow(value)||isempty(value))) || ...
    (isstring(value)&&isscalar(value)&&~ismissing(value));
end
