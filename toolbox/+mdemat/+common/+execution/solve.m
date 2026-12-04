function [solution, report] = solve(problem, algorithm, options)
%SOLVE Run a static numerical process without a State or Solver superclass.
%   Required: [u,inner]=algorithm.Solve(problem,work). Optional Prepare,
%   Finish and Release own preparation, numerical reconstruction and cleanup.
%   sample(problem,u,[]) returns values; observer(event,payload) publishes them.
%   No observer, figure, memory sample or output file is created by default.
%   onFailure="return" exposes a FAILED report; the default rethrows the
%   original exception with execution context attached as a cause.
arguments
    problem
    algorithm (1,1) struct
    options.sample = []
    options.observer = []
    options.assess = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.onFailure (1,1) string {mustBeMember(options.onFailure,["throw","return"])} = "throw"
    options.onOutputFailure (1,1) string {mustBeMember(options.onOutputFailure,["throw","continue"])} = "throw"
end
algorithm=validateProcess(algorithm,{'Solve'}, ...
    {'Solve','Prepare','Finish','Release'});
validateCallbacks(options);
clock=tic;work=[];lease=[];solution=[];inner=struct();
control=mdemat.common.execution.currentControl();
processId=0;if ~isempty(control),processId=control.beginProcess();end
stage='Preparation';tracker=processMonitor(options.runtime,[],"Solve");
outputErrors=struct('Stage',{},'Error',{});
report=struct('Status','RUNNING','Reason','','Stage',stage,'Seconds',0, ...
    'InnerReport',inner,'Assessment',struct(),'Error',struct(),'OutputErrors',outputErrors);
if ~isempty(control),report.ControlProcessId=processId;end
failure=[];
try
    phase(stage);
    if isfield(algorithm,'Prepare'),work=algorithm.Prepare(problem);end
    if isfield(algorithm,'Release')
        [lease,guard]=resourceCleanup(algorithm.Release,work);
    end
    emit('prepared',[],[]);
    if ~isempty(control),control.boundary(controlEvent('prepared'),[],report);end
    if isempty(control)||~control.StopRequested
        stage='Solve';phase(stage);
        [solution,inner]=algorithm.Solve(problem,work);
        if ~isstruct(inner)||~isscalar(inner)
            error('mdemat:execution:InvalidReport','The numerical kernel must return a scalar report struct.');
        end
        if isfield(algorithm,'Finish')
            stage='Finish';phase(stage);
            [solution,inner]=algorithm.Finish(problem,solution,work,inner);
        end
        if ~isempty(control),control.boundary(controlEvent('solved'),solution,inner);end
        if ~isempty(options.assess)&&(isempty(control)||~control.StopRequested)
            stage='Assessment';phase(stage);report.Assessment=options.assess(problem,solution,[]);
        end
    end
    report.Status='COMPLETED';report.Reason='Completed';
    if ~isempty(control)&&control.StopRequested,report.Status='PARTIAL';report.Reason='Cancelled';end
catch caught
    failure=caught;report.Status='FAILED';report.Reason='Exception';report.Error=processError(caught);
    if strcmp(stage,'Finish'),solution=[];end
end
report.Stage=stage;report.InnerReport=inner;
try
    emit('terminated',solution,[]);
catch caught
    if isempty(failure),failure=caught;report.Status='FAILED';report.Reason='Exception';report.Error=processError(caught);report.Stage='Observation';
    else,report.OutputErrors(end+1)=struct('Stage','Observation','Error',processError(caught));end
end
try
    release();
catch caught
    if isempty(failure),failure=caught;report.Status='FAILED';report.Reason='Exception';report.Error=processError(caught);report.Stage='Release';
    else,failure=addCause(failure,caught);end
end
report.OutputErrors=outputErrors;report.Seconds=toc(clock);
if ~isempty(failure),report.Error=processError(failure);end
if ~isempty(tracker)
    identifier='';message='';if ~isempty(failure),identifier=failure.identifier;message=failure.message;end
    report.Runtime=tracker.finish(report.Status,identifier,message);
end
clear guard
if ~isempty(control)
    control.recordProcess(report,solution);
    if isempty(failure),control.throwIfStopped();end
end
if ~isempty(failure)&&options.onFailure=="throw"
    context=MException('mdemat:execution:FailureContext','Static process failed during %s.',report.Stage);
    rethrow(addCause(failure,context));
end

    function phase(name)
        if ~isempty(control),control.phase(name);end
        if ~isempty(tracker),tracker.phase(name);end
    end
    function value=controlEvent(kind)
        value=struct('Kind',kind,'Stage',stage,'Index',double(strcmp(kind,'solved')), ...
            'Time',[],'Status',report.Status);
        value.ControlProcessId=processId;
    end
    function emit(kind,values,time)
        if isempty(options.observer)&&isempty(options.sample),return;end
        previous=stage;phase('Observation');
        try
            payload=[];
            if ~isempty(options.sample)&&~strcmp(kind,'prepared'),payload=options.sample(problem,values,time);end
            if ~isempty(options.observer)
                event=struct('Kind',kind,'Stage',previous,'Index',0,'Time',time, ...
                    'StepSize',[],'Status',report.Status);
                options.observer(event,payload);
            end
        catch caught
            outputErrors(end+1)=struct('Stage','Observation','Error',processError(caught));
            if options.onOutputFailure=="throw",stage='Observation';rethrow(caught);end
        end
        phase(previous);
    end
    function release()
        if isempty(lease),return;end
        phase('Release');lease.close();
    end
end

function validateCallbacks(options)
for name={'sample','observer','assess'}
    value=options.(name{1});
    if ~isempty(value)&&(~isa(value,'function_handle')||~isscalar(value))
        error('mdemat:execution:InvalidCallback','%s must be empty or a scalar function handle.',name{1});
    end
end
end
