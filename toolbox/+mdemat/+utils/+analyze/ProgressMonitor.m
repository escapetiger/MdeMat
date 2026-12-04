classdef ProgressMonitor < handle
    %PROGRESSMONITOR Own bounded phase, time and memory observations.
    %   The numerical method owns its accepted state and numerical clock.
    %   This monitor stores reported values only. Public lifecycle guards
    %   remain here; protected sampling/output stages support concrete
    %   subclasses. Constructors never call an overridable operation.
    %   reset explicitly begins a new run. bindRun never resets statistics.
    properties (Dependent, SetAccess = private)
        IsFresh
        IsFinished
    end
    properties (Access = private)
        Settings
        ConfiguredInitialTime
        ConfiguredFinalTime
        InitialTime
        FinalTime
        PhaseNames
        WorkPhase
        ClockFunction
        MemorySampler
        StartedAt
        PhaseStartedAt
        CurrentPhase = 'Other'
        Stages
        AcceptedCount = 0
        AcceptedTime = []
        WorkStartedAt = NaN
        LastOutput = -Inf
        LastMemory = -Inf
        Memory
        MemoryStart = NaN
        MemoryAttempted = false
        FirstAvailableBytes = NaN
        FirstAvailableElapsed = NaN
        MemoryMaximum = NaN
        MemoryCount = 0
        ObservationErrors = struct('Phase', {}, 'Identifier', {}, 'Message', {})
        Callback
        Printing = false
        Status = 'RUNNING'
        Finished = false
        FinishedAt = NaN
        TerminalIdentifier = ''
        TerminalMessage = ''
        FrozenReport = struct()
        Busy = false
        ClockBusy = false
        InSnapshot = false
        Touched = false
        RunBound = false
    end
    methods
        function obj = ProgressMonitor(settings, options)
            arguments
                settings (1,1) struct
                options.initialTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
                options.finalTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
                options.phases (1,:) string = ["Work","Reporting","Other"]
                options.workPhase (1,1) string = "Work"
                options.clock = []
                options.memorySampler = @mdemat.utils.analyze.memorySnapshot
            end
            obj.Settings = mdemat.utils.analyze.progressSettings(settings);
            obj.PhaseNames = phaseNames(options.phases,options.workPhase);
            if isempty(options.clock)
                token=tic; obj.ClockFunction=@()toc(token);
            else
                assert(isa(options.clock,'function_handle') && isscalar(options.clock), ...
                    'mdemat:execution:Clock','The internal clock must be callable.');
                obj.ClockFunction=options.clock;
            end
            assert(isa(options.memorySampler,'function_handle') && isscalar(options.memorySampler), ...
                'mdemat:execution:MemorySampler','The memory sampler must be callable.');
            validateInterval(options.initialTime,options.finalTime);
            obj.ConfiguredInitialTime=options.initialTime; obj.ConfiguredFinalTime=options.finalTime;
            obj.WorkPhase=char(options.workPhase); obj.MemorySampler=options.memorySampler;
            % A direct source reading cannot access uninitialized child fields.
            obj.initializeStatistics(checkedStamp(obj.ClockFunction(),-Inf));
        end
        function value=get.IsFresh(obj)
            value=~obj.Finished && ~obj.Touched && ~obj.RunBound && ~obj.Busy;
        end
        function value=get.IsFinished(obj), value=obj.Finished; end
    end
    methods (Sealed)
        function policy=settings(obj)
            %SETTINGS Value output policy, without a live observer closure.
            % This view is for final formatting, not cloning the monitor.
            policy=obj.Settings;policy.Callback=[];
        end
        function value=interval(obj)
            %INTERVAL Declared complete endpoints, or [] while still unknown.
            if isempty(obj.InitialTime) || isempty(obj.FinalTime),value=[];
            else,value=[obj.InitialTime,obj.FinalTime];end
        end
        function bindRun(obj,phases,workPhase,interval)
            %BINDRUN Bind the phase vocabulary/interval of an unused observer.
            obj.requireIdle();
            assert(obj.IsFresh,'mdemat:execution:RuntimeAlreadyUsed', ...
                'Explicitly reset a caller-owned monitor before another run.');
            names=phaseNames(phases,workPhase);
            if isempty(interval)
                initial=[]; final=[];
            else
                assert(isnumeric(interval) && isreal(interval) && isequal(size(interval),[1,2]) && ...
                    all(isfinite(interval)), 'mdemat:execution:RuntimeTimeBinding', ...
                    'An observation interval is empty or two finite ordered times.');
                initial=double(interval(1)); final=double(interval(2));
            end
            validateInterval(initial,final);
            if ~isempty(obj.InitialTime) || ~isempty(obj.FinalTime)
                assert(isequal(obj.InitialTime,initial) && isequal(obj.FinalTime,final), ...
                    'mdemat:execution:RuntimeTimeBinding', ...
                    'The supplied monitor declares a different interval.');
            end
            obj.InitialTime=initial; obj.FinalTime=final; obj.AcceptedTime=initial;
            obj.PhaseNames=names; obj.WorkPhase=char(workPhase);
            obj.Stages=emptyStages(names); obj.RunBound=true;
        end
        function bindTime(obj,initialTime,finalTime)
            obj.requireMutable(); guard=obj.enter(); %#ok<NASGU>
            assert(obj.AcceptedCount==0, ...
                'mdemat:execution:RuntimeTimeBinding', ...
                'Confirm an observation interval before accepted work.');
            validateInterval(initialTime,finalTime);
            assert(~isempty(initialTime) && ~isempty(finalTime), ...
                'mdemat:execution:RuntimeTimeBinding','Both initialized endpoints are required.');
            assert((isempty(obj.InitialTime) || isequal(obj.InitialTime,initialTime)) && ...
                (isempty(obj.FinalTime) || isequal(obj.FinalTime,finalTime)), ...
                'mdemat:execution:RuntimeTimeBinding','Initialized time conflicts with the declared interval.');
            obj.InitialTime=initialTime; obj.FinalTime=finalTime;
            obj.AcceptedTime=initialTime;
        end
        function phase(obj,name,announce)
            obj.requireMutable(); guard=obj.enter(); %#ok<NASGU>
            if nargin<3,announce=false;end
            assert(isTextScalar(name) && ismember(char(name),obj.PhaseNames) && ~strcmp(name,'Reporting'), ...
                'mdemat:execution:RuntimePhase','Unknown controller phase.');
            assert(islogical(announce) && isscalar(announce) || ...
                isnumeric(announce) && isreal(announce) && isscalar(announce) && ismember(announce,[0,1]), ...
                'mdemat:execution:RuntimePhase','Announcement must be a scalar logical.');
            stamp=obj.currentStamp(); obj.commit(stamp);
            obj.CurrentPhase=char(name); obj.Touched=true;
            if strcmp(obj.CurrentPhase,obj.WorkPhase) && isnan(obj.WorkStartedAt)
                obj.WorkStartedAt=stamp;
            end
            if announce,obj.emit(obj.CurrentPhase,true,stamp);end
        end
        function accepted(obj,step,acceptedTime)
            obj.requireMutable(); guard=obj.enter(); %#ok<NASGU>
            assert(isnumeric(step) && isreal(step) && isscalar(step) && isfinite(step) && ...
                step>=obj.AcceptedCount && step==fix(step), ...
                'mdemat:execution:AcceptedStep','Accepted counts must be finite and nondecreasing.');
            assert(isempty(acceptedTime) || isnumeric(acceptedTime) && isreal(acceptedTime) && ...
                isscalar(acceptedTime) && isfinite(acceptedTime) && ...
                (isempty(obj.AcceptedTime) || acceptedTime>=obj.AcceptedTime), ...
                'mdemat:execution:AcceptedTime','Accepted times must be finite and nondecreasing.');
            % Validate the clock before publishing a candidate count/time.
            stamp=obj.currentStamp();
            obj.AcceptedCount=step; obj.AcceptedTime=acceptedTime; obj.Touched=true;
            obj.emit(obj.WorkPhase,false,stamp);
        end
        function report=finish(obj,finalStatus,identifier,message)
            obj.requireIdle();
            if obj.Finished,report=obj.FrozenReport;return;end
            guard=obj.enter(); %#ok<NASGU>
            if nargin<3,identifier='';end
            if nargin<4,message='';end
            assert(isTextScalar(finalStatus) && ismember(char(finalStatus),{'COMPLETED','PARTIAL','FAILED'}) && ...
                isTextScalar(identifier) && isTextScalar(message), ...
                'mdemat:execution:RuntimeStatus','Use a terminal status and scalar text diagnostics.');
            stamp=obj.currentStamp();
            obj.Status=char(finalStatus); obj.TerminalIdentifier=char(identifier);
            obj.TerminalMessage=char(message); obj.Touched=true;
            obj.emit('Finished',true,stamp);
            stop=obj.observationStamp(obj.PhaseStartedAt);
            obj.commit(stop); obj.FinishedAt=stop; obj.Finished=true;
            report=obj.makeSnapshot(stop); obj.FrozenReport=report;
        end
        function report=snapshot(obj)
            if obj.Finished,report=obj.FrozenReport;return;end
            assert(~obj.ClockBusy,'mdemat:execution:RuntimeBusy', ...
                'A clock source cannot recursively read its monitor.');
            report=obj.makeSnapshot(obj.currentStamp());
        end
        function reset(obj)
            %RESET Explicitly restart observations, retaining configured policy.
            obj.requireIdle(); guard=obj.enter(); %#ok<NASGU>
            obj.initializeStatistics(obj.currentStamp());
        end
    end
    methods (Access = protected)
        function stamp=readClock(obj)
            % Overrides retain the constructor clock's seconds/origin.
            stamp=obj.ClockFunction();
        end
        function memory=sampleMemory(obj), memory=obj.MemorySampler(); end
        function writeProgress(obj,value)
            mdemat.utils.analyze.reportProgress(value,file=obj.Settings.File,style=obj.Settings.Style);
        end
        function report=decorateReport(~,report)
            % Specializations may add metadata/schema, preserving observations.
        end
    end
    methods (Access = private)
        function initializeStatistics(obj,stamp)
            obj.InitialTime=obj.ConfiguredInitialTime;obj.FinalTime=obj.ConfiguredFinalTime;
            obj.StartedAt=stamp;obj.PhaseStartedAt=stamp;obj.CurrentPhase='Other';
            obj.Stages=emptyStages(obj.PhaseNames);obj.AcceptedCount=0;obj.AcceptedTime=obj.InitialTime;
            obj.WorkStartedAt=NaN;obj.LastOutput=-Inf;obj.LastMemory=-Inf;
            obj.Memory=unavailable('No sample has been requested.');obj.MemoryStart=NaN;
            obj.MemoryAttempted=false;obj.FirstAvailableBytes=NaN;obj.FirstAvailableElapsed=NaN;
            obj.MemoryMaximum=NaN;obj.MemoryCount=0;
            obj.ObservationErrors=struct('Phase',{},'Identifier',{},'Message',{});
            obj.Callback=obj.Settings.Callback;obj.Printing=obj.Settings.Level>0;
            obj.Status='RUNNING';obj.Finished=false;obj.FinishedAt=NaN;
            obj.TerminalIdentifier='';obj.TerminalMessage='';obj.FrozenReport=struct();
            obj.Touched=false;obj.RunBound=false;
        end
        function requireIdle(obj)
            assert(~obj.Busy && ~obj.InSnapshot && ~obj.ClockBusy,'mdemat:execution:RuntimeBusy', ...
                'An observation callback cannot mutate its active monitor.');
        end
        function requireMutable(obj)
            obj.requireIdle();
            assert(~obj.Finished,'mdemat:execution:RuntimeFinished','A terminal report is immutable.');
        end
        function guard=enter(obj)
            obj.Busy=true;guard=onCleanup(@()obj.leave());
        end
        function leave(obj),obj.Busy=false;end
        function stamp=currentStamp(obj)
            assert(~obj.ClockBusy,'mdemat:execution:RuntimeBusy','A clock source cannot recursively read itself.');
            obj.ClockBusy=true;guard=onCleanup(@()obj.leaveClock());
            stamp=checkedStamp(obj.readClock(),obj.PhaseStartedAt);
        end
        function leaveClock(obj),obj.ClockBusy=false;end
        function stamp=observationStamp(obj,fallback)
            try
                stamp=obj.currentStamp();
            catch failure
                obj.recordFailure(failure,'Reporting');stamp=fallback;
            end
        end
        function commit(obj,stamp)
            obj.Stages.(obj.CurrentPhase)=obj.Stages.(obj.CurrentPhase)+stamp-obj.PhaseStartedAt;
            obj.PhaseStartedAt=stamp;
        end
        function value=progress(obj,stamp)
            fraction=NaN;remaining=NaN;
            if ~isempty(obj.AcceptedTime) && ~isempty(obj.InitialTime) && ~isempty(obj.FinalTime)
                span=obj.FinalTime-obj.InitialTime;
                if span>0
                    fraction=min(1,max(0,(obj.AcceptedTime-obj.InitialTime)/span));
                    if fraction>0 && isfinite(obj.WorkStartedAt)
                        remaining=max(0,(1-fraction)/fraction*(stamp-obj.WorkStartedAt));
                    end
                elseif span==0 && strcmp(obj.Status,'COMPLETED'),fraction=1;remaining=0;
                end
            end
            value=struct('Phase',obj.CurrentPhase,'Status',obj.Status,'AcceptedStep',obj.AcceptedCount, ...
                'Time',obj.AcceptedTime,'InitialTime',obj.InitialTime,'FinalTime',obj.FinalTime, ...
                'ElapsedSeconds',stamp-obj.StartedAt,'Progress',fraction, ...
                'EstimatedRemainingSeconds',remaining,'Memory',obj.Memory);
        end
        function emit(obj,displayPhase,force,stamp)
            outputDue=force || stamp-obj.LastOutput>=obj.Settings.UpdateInterval;
            memoryDue=obj.Settings.MemoryEnabled && (force || stamp-obj.LastMemory>=obj.Settings.MemoryInterval);
            if ~outputDue && ~memoryDue,return;end
            obj.commit(stamp);
            if memoryDue
                try
                    candidate=validatedMemory(obj.sampleMemory());
                    if candidate.Available
                        if ~obj.MemoryAttempted,obj.MemoryStart=candidate.Bytes;end
                        if isnan(obj.FirstAvailableBytes)
                            obj.FirstAvailableBytes=candidate.Bytes;obj.FirstAvailableElapsed=stamp-obj.StartedAt;
                        end
                        if isnan(obj.MemoryMaximum),obj.MemoryMaximum=candidate.Bytes;
                        else,obj.MemoryMaximum=max(obj.MemoryMaximum,candidate.Bytes);end
                        obj.MemoryCount=obj.MemoryCount+1;
                    end
                    obj.Memory=candidate;
                catch failure
                    obj.Memory=unavailable(sprintf('%s: %s',failure.identifier,failure.message));
                end
                obj.MemoryAttempted=true;obj.LastMemory=stamp;
            end
            if outputDue
                value=obj.progress(stamp);value.Phase=char(displayPhase);
                if obj.Printing
                    try
                        obj.writeProgress(value);
                    catch failure
                        obj.recordFailure(failure,displayPhase);obj.Printing=false;
                    end
                end
                if ~isempty(obj.Callback)
                    try
                        obj.Callback(value);
                    catch failure
                        obj.recordFailure(failure,displayPhase);obj.Callback=[];
                    end
                end
                failures=progressObservation('publish',value);
                for observerIndex=1:numel(failures)
                    obj.recordFailure(failures{observerIndex},displayPhase);
                end
                obj.LastOutput=stamp;
            end
            stop=obj.observationStamp(stamp);
            obj.Stages.Reporting=obj.Stages.Reporting+stop-stamp;obj.PhaseStartedAt=stop;
        end
        function recordFailure(obj,failure,phase)
            obj.ObservationErrors(end+1)=struct('Phase',char(phase), ...
                'Identifier',failure.identifier,'Message',failure.message);
        end
        function report=makeSnapshot(obj,stamp)
            report=obj.rawSnapshot(stamp);
            if obj.InSnapshot,return;end
            obj.InSnapshot=true;guard=onCleanup(@()obj.leaveSnapshot());
            try
                candidate=obj.decorateReport(report);
                assert(isstruct(candidate) && isscalar(candidate) && all(isfield(candidate,fieldnames(report))), ...
                    'mdemat:execution:RuntimeReport','Report decoration must retain the observation record.');
                fields=setdiff(fieldnames(report),{'Schema'});
                assert(all(cellfun(@(name)isequaln(candidate.(name),report.(name)),fields)) && ...
                    isTextScalar(candidate.Schema),'mdemat:execution:RuntimeReport', ...
                    'Report decoration can add metadata, not alter accepted observations.');
                report=candidate;
            catch failure
                report.ObservationErrors(end+1)=struct('Phase','Reporting', ...
                    'Identifier',failure.identifier,'Message',failure.message);
                report.ObserverStatus='FAILED';
            end
        end
        function leaveSnapshot(obj),obj.InSnapshot=false;end
        function report=rawSnapshot(obj,stamp)
            values=obj.Stages;
            if ~obj.Finished,values.(obj.CurrentPhase)=values.(obj.CurrentPhase)+stamp-obj.PhaseStartedAt;end
            report=obj.progress(stamp);
            if obj.Finished,report.Phase='Finished';end
            report.Schema='MdeMat.progressReport';report.Version=1;report.StageSeconds=values;
            report.Memory=struct('Available',obj.Memory.Available,'StartBytes',obj.MemoryStart, ...
                'EndBytes',obj.Memory.Bytes,'SampledMaxBytes',obj.MemoryMaximum, ...
                'SampleCount',obj.MemoryCount,'SampleIntervalSeconds',obj.Settings.MemoryInterval, ...
                'StartAvailable',isfinite(obj.MemoryStart),'FirstAvailableBytes',obj.FirstAvailableBytes, ...
                'FirstAvailableElapsedSeconds',obj.FirstAvailableElapsed,'PeakMeasured',false, ...
                'Reason',obj.Memory.Reason,'Scope','Current MATLAB process; sampled maximum, not actual peak');
            report.ErrorIdentifier=obj.TerminalIdentifier;report.ErrorMessage=obj.TerminalMessage;
            report.ObservationErrors=obj.ObservationErrors;report.ObserverStatus='OK';
            if ~isempty(obj.ObservationErrors),report.ObserverStatus='FAILED';end
        end
    end
end
function names=phaseNames(phases,work)
assert(isstring(phases) && isvector(phases) && isTextScalar(work), ...
    'mdemat:execution:RuntimePhase','Declare phase names and one work phase.');
names=reshape(cellstr(phases),1,[]);
assert(numel(unique(names))==numel(names) && all(cellfun(@isvarname,names)) && ...
    all(ismember({'Reporting','Other'},names)) && ismember(char(work),names) && ~strcmp(work,'Reporting'), ...
    'mdemat:execution:RuntimePhase','Declare unique phases including Other/Reporting and a work phase.');
end
function value=emptyStages(names)
value=cell2struct(num2cell(zeros(size(names))),names,2);
end
function stamp=checkedStamp(stamp,previous)
assert(isnumeric(stamp) && isreal(stamp) && isscalar(stamp) && isfinite(stamp) && stamp>=previous, ...
    'mdemat:execution:Clock','A finite monotone clock is required.');
stamp=double(stamp);
end
function validateInterval(initial,final)
valid=@(x)isempty(x) || isnumeric(x) && isreal(x) && isscalar(x) && isfinite(x);
assert(valid(initial) && valid(final) && (isempty(initial) || isempty(final) || final>=initial), ...
    'mdemat:execution:RuntimeTimeBinding','Use finite ordered real endpoints.');
end
function flag=isTextScalar(value)
flag=ischar(value) && (isrow(value) || isempty(value)) || ...
    isstring(value) && isscalar(value) && ~ismissing(value);
end
function candidate=validatedMemory(candidate)
assert(isstruct(candidate) && isscalar(candidate) && all(isfield(candidate,{'Available','Bytes'})) && ...
    islogical(candidate.Available) && isscalar(candidate.Available) && ...
    isnumeric(candidate.Bytes) && isreal(candidate.Bytes) && isscalar(candidate.Bytes), ...
    'mdemat:execution:MemorySample','The sampler returned an invalid record.');
if ~isfield(candidate,'Reason'),candidate.Reason='';end
assert(isTextScalar(candidate.Reason),'mdemat:execution:MemorySample','A memory diagnostic must be scalar text.');
assert(isfinite(candidate.Bytes) && candidate.Bytes>=0 || ~candidate.Available && isnan(candidate.Bytes), ...
    'mdemat:execution:MemorySample','Bytes are nonnegative, or NaN when unavailable.');
end
function record=unavailable(reason)
record=struct('Available',false,'Bytes',NaN,'Reason',char(reason));
end
