function [final, report, continuation] = evolve(problem, initial, interval, stepper, options)
%EVOLVE Organize accepted numerical steps on a single authoritative clock.
%   [candidate,nextWork,info]=Advance(problem,accepted,[tNow,tNext],work).
%   info.Accepted is a scalar logical; accepted means the complete endpoint.
%   Methods own errors, constraints, field layouts and rank. This driver never
%   vectorizes a state or interprets its norm. Rejection requires an explicitly
%   transactional stepper and the adaptive schedule; Mutable adapters
%   can only accept steps. Native value work is retained on rejected trials.
%   See docs/standards.md for continuation and resource ownership.
arguments
    problem
    initial
    interval (1,2) double {mustBeReal,mustBeFinite}
    stepper (1,1) struct
    options.stepSize (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.schedule (1,1) string {mustBeMember(options.schedule,["fixed-anchored","adaptive","retry","owner"])} = "fixed-anchored"
    options.maxAcceptedSteps (1,1) double {mustBeNonnegative} = Inf
    options.maxConsecutiveRejects (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 32
    options.continuation (1,1) struct = struct()
    options.sample = []
    options.observer = []
    options.assess = []
    options.stop = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.checkpoint = []
    options.modelIdentity (1,1) struct = struct()
    options.methodIdentity (1,1) struct = struct()
    options.history (1,1) logical = false
    options.maxHistory (1,1) double {mustBeNonnegative} = Inf
    options.onFailure (1,1) string {mustBeMember(options.onFailure,["throw","return"])} = "throw"
    options.onOutputFailure (1,1) string {mustBeMember(options.onOutputFailure,["throw","continue"])} = "throw"
end
stepper=validateProcess(stepper,{'Advance'}, ...
    {'Advance','Propose','DelegatedClock','Prepare','Capture','CaptureState','RestoreState','Finish','Release','Mutable', ...
    'SupportsRejection','WorkValueSafe','StateValueSafe'});
validateCallbacks(options);
validateLimit(options.maxAcceptedSteps);validateLimit(options.maxHistory);
if interval(2)<interval(1),error('mdemat:execution:TimeInterval','Use a finite ordered forward interval.');end
schedule=options.schedule;if schedule=="retry",schedule="adaptive";end
mutable=flag(stepper,'Mutable');
if schedule=="adaptive" && (~flag(stepper,'SupportsRejection')||mutable)
    error('mdemat:execution:RejectionCapability','Adaptive scheduling requires transactional rejection support.');
end
if schedule=="owner" && ~isfield(stepper,'Propose')
    error('mdemat:execution:MissingProposal','The accepted-only owner schedule requires Propose(problem,state,time,work).');
end
requestedCapture=nargout>=3 || ~isempty(options.checkpoint);
checkpointRequested=~isempty(options.checkpoint);
t=interval(1);anchor=t;nominalIndex=0;acceptedIndex=0;nextStep=options.stepSize;
accepted=initial;methodState=[];work=[];lease=[];safe=true;
resumed=~isempty(fieldnames(options.continuation));
if resumed
    saved=validateContinuation(options.continuation,interval,options,schedule);
    accepted=saved.State;
    if isfield(stepper,'RestoreState'),accepted=stepper.RestoreState(accepted);end
    t=saved.Time;anchor=saved.Anchor;nominalIndex=saved.NominalIndex;
    acceptedIndex=saved.AcceptedIndex;nextStep=saved.NextStepSize;methodState=saved.MethodState;
end
if options.history && ~isfield(stepper,'CaptureState') && ~flag(stepper,'StateValueSafe') && ~valueSafe(accepted)
    error('mdemat:execution:UnsafeHistory','History needs value states or an explicit StateValueSafe owner declaration.');
end
clock=tic;count=0;rejected=0;consecutive=0;lastStep=[];inner=struct();
control=mdemat.common.execution.currentControl();
processId=0;if ~isempty(control),processId=control.beginProcess();end
stage='Preparation';outputErrors=struct('Stage',{},'Error',{});failure=[];
tracker=processMonitor(options.runtime,[t,interval(2)],"Advance");
historyTimes=zeros(0,1);historyStates=cell(0,1);
continuation=struct();
report=struct('Status','RUNNING','Reason','','Stage',stage,'FinalTime',t, ...
    'AcceptedSteps',0,'RejectedSteps',0,'AcceptedIndex',acceptedIndex,'Seconds',0, ...
    'InnerReport',inner,'Assessment',struct(),'Error',struct(), ...
    'OutputErrors',outputErrors,'ContinuationAvailable',false,'Resumed',resumed);
if ~isempty(control),report.ControlProcessId=processId;end
try
    phase(stage);
    if isfield(stepper,'Prepare'),work=stepper.Prepare(problem,accepted,t,methodState);
    else,work=methodState;end
    if isfield(stepper,'Release')
        [lease,guard]=resourceCleanup(stepper.Release,work);
    end
    if checkpointRequested && ~canCapture()
        error('mdemat:execution:UnsupportedCheckpoint','Checkpoint requests need independent state and method-memory capture.');
    end
    retainHistory();emit('prepared');controlBoundary('prepared');
    cancelled=shouldStop();
    finalIndex=nominalStepCount(interval(2)-anchor,options.stepSize);
    while t<interval(2) && count<options.maxAcceptedSteps && ~cancelled
        safe=~mutable;
        if schedule=="fixed-anchored"
            index=nominalIndex+1;
            if index>=finalIndex,target=interval(2);
            else,target=min(interval(2),anchor+index*options.stepSize);end
        elseif schedule=="owner"
            stage='Preparation';phase(stage);
            target=stepper.Propose(problem,accepted,t,work);
        else
            target=min(interval(2),t+nextStep);
        end
        if ~isnumeric(target)||~isreal(target)||~isscalar(target)|| ...
                ~isfinite(target)||target<=t||target>interval(2)
            error('mdemat:execution:NoTimeProgress','The proposed endpoint has no finite representable forward advance.');
        end
        stage='Advance';phase(stage);safe=~mutable;
        [candidate,nextWork,info]=stepper.Advance(problem,accepted,[t,target],work);
        validateStepInfo(info);
        if ~info.Accepted
            if schedule~="adaptive"
                error('mdemat:execution:UnexpectedRejection','A fixed anchored process must accept its proposed step.');
            end
            if ~isfield(info,'NextStepSize') || info.NextStepSize>=target-t
                error('mdemat:execution:InvalidRetry','Rejection requires a strictly smaller positive NextStepSize.');
            end
            nextStep=info.NextStepSize;rejected=rejected+1;consecutive=consecutive+1;
            if consecutive>=options.maxConsecutiveRejects
                error('mdemat:execution:RejectLimit','The consecutive rejection limit was reached.');
            end
            continue;
        end
        if isfield(stepper,'DelegatedClock')
            committed=stepper.DelegatedClock(nextWork);
            if ~isnumeric(committed)||~isreal(committed)||~isscalar(committed)||committed~=target
                error('mdemat:execution:DelegatedClock','The delegated owner clock must commit exactly the proposed endpoint.');
            end
        end
        % Commit all numerical data together, before any observer or IO.
        accepted=candidate;work=nextWork;t=target;safe=true;
        if ~isempty(lease),lease.update(work);end
        count=count+1;acceptedIndex=acceptedIndex+1;consecutive=0;
        lastStep=target-report.FinalTime;report.FinalTime=t;
        if schedule=="fixed-anchored",nominalIndex=nominalIndex+1;
        elseif isfield(info,'NextStepSize'),nextStep=info.NextStepSize;end
        if isfield(info,'InnerReport'),inner=info.InnerReport;end
        if ~isempty(tracker),tracker.accepted(count,t);end
        retainHistory();stage='Observation';controlBoundary('accepted');emit('accepted');
        if checkpointRequested
            stage='Checkpoint';phase(stage);
            try
                options.checkpoint(capture());
            catch caught
                handleOutputError(caught,'Checkpoint');
            end
        end
        cancelled=shouldStop();
    end
    if cancelled&&~isempty(control)&&control.StopRequested
        report.Status='PARTIAL';report.Reason='Cancelled';
    elseif t==interval(2)
        report.Status='COMPLETED';report.Reason='FinalTime';
    elseif cancelled
        report.Status='PARTIAL';report.Reason='Cancelled';
    else
        report.Status='PARTIAL';report.Reason='StepLimit';
    end
    if requestedCapture && canCapture(),continuation=capture();end
    final=accepted;
    if strcmp(report.Status,'COMPLETED') && isfield(stepper,'Finish')
        stage='Finish';phase(stage);
        % A mutable completion hook can fail after altering its live input.
        % Keep the independent pre-Finish capture; never recapture that input.
        safe=~mutable;
        [final,inner]=stepper.Finish(problem,accepted,work,inner);
        safe=true;
    end
    if ~isempty(options.assess)
        stage='Assessment';phase(stage);report.Assessment=options.assess(problem,final,t);
    end
catch caught
    failure=caught;report.Status='FAILED';report.Reason='Exception';report.Error=processError(caught);
    if ~safe
        final=[];
        % This may already contain a verified, independent pre-Finish value.
        % Advance/Propose failures have no such automatic capture by default.
    else
        final=accepted;
        if requestedCapture && isempty(fieldnames(continuation)) && canCapture()
            try
                continuation=capture();
            catch captureFailure
                failure=addCause(failure,captureFailure);continuation=struct();
            end
        end
    end
end
report.Stage=stage;report.FinalTime=t;report.AcceptedSteps=count;
report.RejectedSteps=rejected;report.AcceptedIndex=acceptedIndex;report.InnerReport=inner;
report.ContinuationAvailable=~isempty(fieldnames(continuation));
report.StateAvailable=safe;
try
    emit('terminated');
catch caught
    if isempty(failure),failure=caught;report.Status='FAILED';report.Reason='Exception';report.Stage='Observation';
    else,failure=addCause(failure,caught);end
end
try
    release();
catch caught
    if isempty(failure),failure=caught;report.Status='FAILED';report.Reason='Exception';report.Stage='Release';
    else,failure=addCause(failure,caught);end
end
if ~isempty(failure),report.Error=processError(failure);end
report.OutputErrors=outputErrors;report.Seconds=toc(clock);
report.History=struct('Time',historyTimes,'State',{historyStates},'Stored',options.history, ...
    'LimitReached',options.history&&numel(historyTimes)>=options.maxHistory, ...
    'Policy','Initial and accepted values, capped by maxHistory; no algorithm history is removed');
if ~isempty(tracker)
    identifier='';message='';if ~isempty(failure),identifier=failure.identifier;message=failure.message;end
    report.Runtime=tracker.finish(report.Status,identifier,message);
end
clear guard
if ~isempty(control)
    control.recordProcess(report,final);
    if isempty(failure),control.throwIfStopped();end
end
if ~isempty(failure)&&options.onFailure=="throw"
    context=MException('mdemat:execution:FailureContext', ...
        'Evolution failed during %s at accepted time %.17g; independent continuation available: %d.', ...
        report.Stage,t,double(report.ContinuationAvailable));
    rethrow(addCause(failure,context));
end

    function phase(name)
        if ~isempty(control),control.phase(name);end
        if ~isempty(tracker),tracker.phase(name);end
    end
    function controlBoundary(kind)
        if ~isempty(control),control.boundary(event(kind),accepted,report);end
    end
    function emit(kind)
        if isempty(options.sample)&&isempty(options.observer),return;end
        phase('Observation');
        try
            payload=[];
            if ~isempty(options.sample)&&safe,payload=options.sample(problem,accepted,t);end
            if ~isempty(options.observer),options.observer(event(kind),payload);end
        catch caught
            stage='Observation';
            handleOutputError(caught,'Observation');
        end
    end
    function record = event(kind)
        record=struct('Kind',kind,'Stage',stage,'Index',count,'AcceptedIndex',acceptedIndex, ...
            'Time',t,'StepSize',lastStep,'Status',report.Status,'StateAvailable',safe);
        if ~isempty(control),record.ControlProcessId=processId;end
    end
    function handleOutputError(caught,where)
        outputErrors(end+1)=struct('Stage',where,'Error',processError(caught));
        if options.onOutputFailure=="throw",rethrow(caught);end
    end
    function yes = shouldStop()
        yes=~isempty(control)&&control.StopRequested;
        if ~isempty(options.stop)
            requested=options.stop(event('boundary'));
            if ~islogical(requested)||~isscalar(requested)
                error('mdemat:execution:InvalidStop','stop(event) must return a logical scalar.');
            end
            yes=yes||requested;
        end
    end
    function yes = canCapture()
        stateSafe=isfield(stepper,'CaptureState')||flag(stepper,'StateValueSafe')||valueSafe(accepted);
        workSafe=isfield(stepper,'Capture')||flag(stepper,'WorkValueSafe')|| ...
            (~isfield(stepper,'Release')&&valueSafe(work));
        yes=safe&&stateSafe&&workSafe;
    end
    function saved = capture()
        memory=work;
        if isfield(stepper,'Capture'),memory=stepper.Capture(work);end
        state=accepted;if isfield(stepper,'CaptureState'),state=stepper.CaptureState(accepted);end
        % Cell payloads, including empty cells, must not expand this envelope.
        saved=struct('Format','mdemat.executionContinuation','Version',1, ...
            'Time',t,'State',{state},'MethodState',{memory},'Schedule',char(schedule), ...
            'Anchor',anchor,'NominalIndex',nominalIndex,'StepSize',options.stepSize, ...
            'NextStepSize',nextStep,'FinalTime',interval(2),'AcceptedIndex',acceptedIndex, ...
            'ModelIdentity',options.modelIdentity,'MethodIdentity',options.methodIdentity);
    end
    function retainHistory()
        if ~options.history||numel(historyTimes)>=options.maxHistory,return;end
        value=accepted;if isfield(stepper,'CaptureState'),value=stepper.CaptureState(accepted);end
        historyTimes(end+1,1)=t;historyStates{end+1,1}=value;
    end
    function release()
        if isempty(lease),return;end
        phase('Release');lease.close();
    end
end

function yes = flag(stepper,name)
yes=isfield(stepper,name)&&stepper.(name);
end

function validateCallbacks(options)
for name={'sample','observer','assess','stop','checkpoint'}
    value=options.(name{1});
    if ~isempty(value)&&(~isa(value,'function_handle')||~isscalar(value))
        error('mdemat:execution:InvalidCallback','%s must be empty or a scalar function handle.',name{1});
    end
end
end

function validateLimit(value)
if ~isreal(value)||isnan(value)||(~isinf(value)&&value~=fix(value))
    error('mdemat:execution:InvalidLimit','Limits must be nonnegative integers or Inf.');
end
end

function validateStepInfo(info)
if ~isstruct(info)||~isscalar(info)||~isfield(info,'Accepted')|| ...
        ~islogical(info.Accepted)||~isscalar(info.Accepted)
    error('mdemat:execution:InvalidStepInfo','Return a scalar info record with logical Accepted.');
end
if isfield(info,'NextStepSize')
    h=info.NextStepSize;
    if ~isnumeric(h)||~isreal(h)||~isscalar(h)||~isfinite(h)||h<=0
        error('mdemat:execution:InvalidRetry','NextStepSize must be finite, real and positive.');
    end
end
if isfield(info,'InnerReport')&&(~isstruct(info.InnerReport)||~isscalar(info.InnerReport))
    error('mdemat:execution:InvalidReport','InnerReport must be a scalar struct.');
end
end

function count = nominalStepCount(span,h)
ratio=span/h;nearest=round(ratio);
if isfinite(ratio)&&nearest>=1&&abs(ratio-nearest)<=4*eps(ratio)
    count=nearest;
else
    count=ceil(ratio);
end
end

function saved = validateContinuation(saved,interval,options,schedule)
fields={'Format','Version','Time','State','MethodState','Schedule','Anchor', ...
    'NominalIndex','StepSize','NextStepSize','FinalTime','AcceptedIndex', ...
    'ModelIdentity','MethodIdentity'};
if ~isequal(sort(fieldnames(saved)),sort(fields(:))) || ...
        ~isequal(saved.Format,'mdemat.executionContinuation')||~isequal(saved.Version,1)|| ...
        ~isequal(saved.Schedule,char(schedule))||~isequal(saved.Anchor,interval(1))|| ...
        ~isequal(saved.FinalTime,interval(2))||~isequal(saved.StepSize,options.stepSize)|| ...
        ~isequaln(saved.ModelIdentity,options.modelIdentity)||~isequaln(saved.MethodIdentity,options.methodIdentity)
    error('mdemat:execution:InvalidContinuation','Continuation schema, horizon, method or model differs.');
end
for name={'Time','Anchor','StepSize','NextStepSize','FinalTime','AcceptedIndex','NominalIndex'}
    v=saved.(name{1});
    if ~isnumeric(v)||~isreal(v)||~isscalar(v)||~isfinite(v)
        error('mdemat:execution:InvalidContinuation','Continuation scalar values must be finite real numbers.');
    end
end
if saved.Time<interval(1)||saved.Time>interval(2)||saved.NextStepSize<=0|| ...
        saved.AcceptedIndex<0||saved.AcceptedIndex~=fix(saved.AcceptedIndex)|| ...
        saved.NominalIndex<0||saved.NominalIndex~=fix(saved.NominalIndex)
    error('mdemat:execution:InvalidContinuation','Continuation time, step or index is invalid.');
end
if schedule=="fixed-anchored"
    expected=min(interval(2),saved.Anchor+saved.NominalIndex*saved.StepSize);
    n=nominalStepCount(interval(2)-saved.Anchor,saved.StepSize);
    if saved.NominalIndex>=n,expected=interval(2);end
    if saved.Time~=expected
        error('mdemat:execution:InvalidContinuation','Fixed-grid time and nominal index disagree.');
    end
end
end
