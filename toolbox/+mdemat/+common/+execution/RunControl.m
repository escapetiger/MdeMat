classdef RunControl < handle
    %RUNCONTROL Scoped cooperative control at committed numerical boundaries.
    % Values are opaque. A stop never originates in an observation callback:
    % the numerical driver publishes/cleans up, then calls throwIfStopped.
    properties (SetAccess=private)
        StopRequested = false
        Reason = ""
        HasAcceptedResult = false
        AcceptedSteps = 0
        CompletedCases = 0
        RequestedCases = 0
        Time = []
        Boundary = struct()
        CurrentBoundary = struct()
        Snapshot = struct()
        Tables = struct()
        Visualization = struct()
        LastStudy = struct()
        ProcessReports = cell(0,1)
        ObservationErrors = struct('Identifier',{},'Message',{})
    end
    properties (Access=private)
        Callback
        Clock
        Phase = 'Preparation'
        PhaseStarted = 0
        StageSeconds = struct()
        MemorySamples = struct('ElapsedSeconds',{},'Available',{},'Bytes',{},'Reason',{})
        MemoryCount = 0
        MemoryStart = NaN
        MemoryEnd = NaN
        MemoryMaximum = NaN
        LastMemory = -Inf
        Closed = false
        NextProcessId = 0
        SnapshotSupplier = []
        PreparedSnapshot = struct()
        PreparedBorrowActive = false
    end
    methods
        function obj=RunControl(callback)
            if nargin<1,callback=[];end
            assert(isempty(callback)||isa(callback,'function_handle')&&isscalar(callback), ...
                'mdemat:execution:ControlCallback','A control observer must be a scalar callback.');
            obj.Callback=callback;obj.Clock=tic;obj.sampleMemory(true);
        end
        function requestStop(obj,reason)
            if nargin<2,reason="UserStop";end
            if ~obj.StopRequested,obj.StopRequested=true;obj.Reason=string(reason);end
        end
        function id=beginProcess(obj)
            % Identity associates borrowed snapshots with one numerical run;
            % nested processes cannot invalidate an earlier case's values.
            obj.NextProcessId=obj.NextProcessId+1;id=obj.NextProcessId;
        end
        function phase(obj,name)
            if obj.Closed,return;end
            now=toc(obj.Clock);key=matlab.lang.makeValidName(obj.Phase);
            if ~isfield(obj.StageSeconds,key),obj.StageSeconds.(key)=0;end
            obj.StageSeconds.(key)=obj.StageSeconds.(key)+now-obj.PhaseStarted;
            obj.Phase=char(name);obj.PhaseStarted=now;
        end
        function boundary(obj,event,value,report,supplier)
            if nargin<4,report=struct();end
            if nargin<5,supplier=[];end
            assert(isempty(supplier)||isa(supplier,'function_handle')&&isscalar(supplier), ...
                'mdemat:execution:SnapshotSupplier','A snapshot supplier must be empty or a scalar callback.');
            if obj.Closed,return;end
            kind=string(event.Kind);
            if kind=="accepted",obj.AcceptedSteps=obj.AcceptedSteps+1;end
            accepted=ismember(kind,["accepted","solved","case"]);
            obj.HasAcceptedResult=obj.HasAcceptedResult||accepted;
            obj.CurrentBoundary=event;
            if kind=="prepared"
                % Borrow the initialized value only during this synchronous
                % observation. It is not accepted work or a stoppable result.
                prepared=obj.PreparedSnapshot;
                if isempty(fieldnames(prepared))||~isequaln(prepared.Event,event)
                    obj.PreparedSnapshot=struct('Value',{value},'Event',event,'Report',report);
                end
                obj.PreparedBorrowActive=true;
                preparedGuard=onCleanup(@()obj.releasePreparedSnapshot()); %#ok<NASGU>
            end
            % Native numeric values retain MATLAB copy-on-write semantics.
            % Mutable workspaces are copied only when a stop is requested.
            if accepted
                if isfield(event,'Time')&&~isempty(event.Time),obj.Time=event.Time;end
                obj.Boundary=event;
                obj.Snapshot=struct('Value',{value},'Event',event,'Report',report, ...
                    'Physical',false,'Available',true,'UnavailableReason','');
                % Borrow extended accepted data only during this synchronous
                % notification. Retaining the callback across steps could
                % pin an entire preallocated history and trigger COW copies.
                obj.SnapshotSupplier=supplier;
            else
                obj.SnapshotSupplier=[];
            end
            if accepted&&~isempty(supplier)
                supplierGuard=onCleanup(@()obj.releaseSnapshotSupplier()); %#ok<NASGU> Scope of the borrowed callback.
            end
            obj.sampleMemory(false);
            if ~isempty(obj.Callback)
                try,obj.Callback(event);
                catch failure,obj.noteObservation(failure);end
            end
            if accepted&&obj.StopRequested&&isa(value,'matlab.mixin.Copyable')
                obj.Snapshot.Value=copy(value);
            end
        end
        function value=sampleSnapshotValue(obj)
            %SAMPLESNAPSHOTVALUE Borrow accepted data on observer demand.
            % No solver, clock or numerical history is created here. A
            % supplier failure is handled by the existing observer boundary.
            value=[];
            if isempty(fieldnames(obj.Snapshot))||~obj.Snapshot.Available,return;end
            value=obj.Snapshot.Value;
            if ~isempty(obj.SnapshotSupplier),value=obj.SnapshotSupplier();end
        end
        function snapshot=samplePreparedValue(obj)
            %SAMPLEPREPAREDVALUE Read initialized data inside its callback only.
            snapshot=struct();if obj.PreparedBorrowActive,snapshot=obj.PreparedSnapshot;end
        end
        function prepareObservation(obj,value,event)
            %PREPAREOBSERVATION Hand off an owner's real initialized payload.
            % Called by its prepared observer immediately before the common
            % prepared boundary; no acceptance, history or clock is changed.
            assert(strcmp(event.Kind,'prepared'),'mdemat:execution:PreparedObservation', ...
                'Initial observation data belongs to a prepared boundary.');
            obj.PreparedSnapshot=struct('Value',{value},'Event',event,'Report',struct());
        end
        function recordProcess(obj,report,~)
            obj.ProcessReports{end+1,1}=compactReport(report);
            if numel(obj.ProcessReports)>256,obj.ProcessReports=obj.ProcessReports(end-255:end);end
            if isempty(fieldnames(obj.Snapshot)),return;end
            tagged=isfield(report,'ControlProcessId');
            owned=tagged&&isfield(obj.Snapshot.Event,'ControlProcessId')&& ...
                report.ControlProcessId==obj.Snapshot.Event.ControlProcessId;
            if owned||~tagged&&~strcmp(obj.CurrentBoundary.Kind,'prepared')
                obj.Snapshot.Report=report;
            end
            if owned&&isfield(report,'StateAvailable')&&~report.StateAvailable&&~obj.Snapshot.Physical
                obj.Snapshot.Value=[];obj.Snapshot.Available=false;
                obj.Snapshot.UnavailableReason='The failed mutable process no longer owns an independent accepted value; its unsafe borrowed value was discarded.';
            end
        end
        function replaceSnapshot(obj,value,event,report)
            % A numerical owner can replace reduced coordinates with its
            % independent physical representation without counting a new step.
            if nargin<4,report=struct();end
            if strcmp(event.Kind,'prepared')||isempty(fieldnames(obj.Snapshot))|| ...
                    strcmp(obj.CurrentBoundary.Kind,'prepared'),return;end
            obj.SnapshotSupplier=[];
            obj.Snapshot=struct('Value',{value},'Event',event,'Report',report, ...
                'Physical',true,'Available',true,'UnavailableReason','');
            % Recovery occurs after the raw accepted-value boundary. Notify
            % observers only once the physical coordinates are available,
            % without counting or publishing a second accepted step.
            if ~isempty(obj.Callback)
                sampled=event;sampled.Kind='sampled';sampled.AcceptedKind=event.Kind;
                sampled.Physical=true;
                try,obj.Callback(sampled);
                catch failure,obj.noteObservation(failure);end
            end
        end
        function requestCases(obj,count)
            obj.RequestedCases=obj.RequestedCases+count;
        end
        function completedCase(obj,event,value,entry)
            obj.CompletedCases=obj.CompletedCases+1;obj.boundary(event,value,entry);
        end
        function recordStudy(obj,results,tables,report)
            obj.LastStudy=struct('Results',{results},'Tables',{tables},'Report',report);
            if isstruct(tables)&&isscalar(tables),obj.publishTables(tables);end
            obj.ProcessReports{end+1,1}=compactReport(report);
            if numel(obj.ProcessReports)>256,obj.ProcessReports=obj.ProcessReports(end-255:end);end
        end
        function publishTables(obj,tables)
            for key=fieldnames(tables).'
                if istable(tables.(key{1})),obj.Tables.(key{1})=tables.(key{1});end
            end
        end
        function addVisualization(obj,name,value)
            key=matlab.lang.makeValidName(char(name));obj.Visualization.(key)=value;
        end
        function noteObservation(obj,failure)
            obj.ObservationErrors(end+1)=struct('Identifier',failure.identifier,'Message',failure.message);
        end
        function value=memoryObservation(obj)
            % Return an existing sample; never sample the MATLAB process here.
            value=obj.MemorySamples(end);value.SampleCount=obj.MemoryCount;
            value.PeakMeasured=false;value.Scope='Current MATLAB process; latest boundary sample';
        end
        function throwIfStopped(obj)
            if obj.StopRequested
                error('mdemat:execution:Stopped','Execution stopped at a committed boundary (%s).',obj.Reason);
            end
        end
        function report=finish(obj,status,configuration)
            if ~obj.Closed
                obj.phase(obj.Phase);obj.sampleMemory(true);obj.Closed=true;obj.Callback=[];
                obj.SnapshotSupplier=[];
                obj.PreparedSnapshot=struct();
                obj.PreparedBorrowActive=false;
            end
            reason=obj.Reason;
            if strlength(reason)==0
                reason="Completed";if strcmp(status,'FAILED'),reason="Exception";end
            end
            memory=struct('Available',isfinite(obj.MemoryStart)||isfinite(obj.MemoryEnd), ...
                'StartBytes',obj.MemoryStart,'EndBytes',obj.MemoryEnd, ...
                'SampledMaxBytes',obj.MemoryMaximum,'SampleCount',obj.MemoryCount, ...
                'Samples',obj.MemorySamples,'StoredSampleCount',numel(obj.MemorySamples), ...
                'PeakMeasured',false,'Scope','Current MATLAB process; sampled retained memory, not allocator peak');
            available=~isempty(fieldnames(obj.Snapshot))&&obj.Snapshot.Available;
            unavailable='';
            if ~isempty(fieldnames(obj.Snapshot)),unavailable=obj.Snapshot.UnavailableReason;end
            report=struct('Schema','MdeMat.experimentObservation','Version','1.0.0', ...
                'Status',char(status),'Reason',char(reason),'ElapsedSeconds',toc(obj.Clock), ...
                'StageSeconds',obj.StageSeconds,'Memory',memory,'AcceptedSteps',obj.AcceptedSteps, ...
                'Time',obj.Time,'CompletedCases',obj.CompletedCases,'RequestedCases',obj.RequestedCases, ...
                'StateAvailable',available,'StateUnavailableReason',unavailable, ...
                'Boundary',compactReport(obj.Boundary),'CurrentBoundary',compactReport(obj.CurrentBoundary), ...
                'Configuration',configuration, ...
                'ObservationErrors',obj.ObservationErrors,'ProcessReports',{obj.ProcessReports});
        end
    end
    methods (Access=private)
        function releasePreparedSnapshot(obj)
            if isvalid(obj),obj.PreparedSnapshot=struct();obj.PreparedBorrowActive=false;end
        end
        function releaseSnapshotSupplier(obj)
            if isvalid(obj),obj.SnapshotSupplier=[];end
        end
        function sampleMemory(obj,force)
            elapsed=toc(obj.Clock);
            if ~force&&elapsed-obj.LastMemory<0.5,return;end
            value=mdemat.utils.analyze.memorySnapshot();
            obj.MemoryCount=obj.MemoryCount+1;obj.LastMemory=elapsed;
            if obj.MemoryCount==1,obj.MemoryStart=value.Bytes;end
            obj.MemoryEnd=value.Bytes;
            if value.Available
                if isnan(obj.MemoryMaximum),obj.MemoryMaximum=value.Bytes;
                else,obj.MemoryMaximum=max(obj.MemoryMaximum,value.Bytes);end
            end
            obj.MemorySamples(end+1)=struct('ElapsedSeconds',elapsed,'Available',value.Available, ...
                'Bytes',value.Bytes,'Reason',value.Reason);
            if numel(obj.MemorySamples)>1024,obj.MemorySamples=obj.MemorySamples(end-1023:end);end
        end
    end
end

function value=compactReport(value)
% Reports describe accepted data; they do not duplicate live field histories.
if isstruct(value)
    for index=1:numel(value)
        for key=fieldnames(value).'
            name=key{1};entry=value(index).(name);
            if strcmp(name,'History')&&isstruct(entry)&&isfield(entry,'State')
                entry=rmfield(entry,'State');entry.StateValuesOmitted=true;
            end
            value(index).(name)=compactReport(entry);
        end
    end
elseif iscell(value)
    for index=1:numel(value),value{index}=compactReport(value{index});end
elseif isnumeric(value)&&~isreal(value)
    value=struct('Real',real(value),'Imaginary',imag(value));
elseif ~(isnumeric(value)||islogical(value)||ischar(value)||isstring(value))
    value=struct('OpaqueType',class(value),'ValueOmitted',true);
end
end
