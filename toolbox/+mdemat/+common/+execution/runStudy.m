function [results, tables, report] = runStudy(cases, solveCase, options)
%RUNSTUDY Run an explicit finite case sequence and retain failures by case.
%   [value,inner]=solveCase(caseValue,index). Optional assess(caseValue,value,
%   inner,index) returns independent scientific observations. This function
%   never refines a mesh or infers an exact solution. summary(assessments)
%   may produce domain-specific tables; their absence is not a validation PASS.
arguments
    cases
    solveCase (1,1) function_handle
    options.assess = []
    options.summary = []
    options.observer = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.onFailure (1,1) string {mustBeMember(options.onFailure,["throw","continue"])} = "throw"
end
for name={'assess','summary','observer'}
    fn=options.(name{1});
    if ~isempty(fn)&&(~isa(fn,'function_handle')||~isscalar(fn))
        error('mdemat:execution:InvalidCallback','%s must be a scalar function handle.',name{1});
    end
end
if ~iscell(cases)&&~isstruct(cases)
    error('mdemat:execution:StudyCases','Supply an explicit cell or struct case sequence.');
end
count=numel(cases);results=cell(count,1);assessments=cell(count,1);tables=[];
emptyError=struct();
entries=repmat(struct('Index',0,'Status','NOT_RUN','Seconds',0, ...
    'InnerReport',struct(),'Assessment',struct(),'Error',emptyError),count,1);
tracker=processMonitor(options.runtime,[],"Solve");clock=tic;
control=mdemat.common.execution.currentControl();stopped=false;
if ~isempty(control),control.requestCases(count);end
for k=1:count
    if ~isempty(control)&&control.StopRequested,stopped=true;break;end
    if iscell(cases),item=cases{k};else,item=cases(k);end
    token=tic;entries(k).Index=k;
    try
        if ~isempty(tracker),tracker.phase('Solve');end
        [results{k},inner]=solveCase(item,k);
        if ~isstruct(inner)||~isscalar(inner)
            error('mdemat:execution:InvalidReport','Each case must return a scalar inner report.');
        end
        entries(k).InnerReport=inner;entries(k).Status='COMPLETED';
        if isfield(inner,'Status')&&ismember(string(inner.Status),["FAILED","PARTIAL"])
            entries(k).Status=char(inner.Status);
        end
        if ~isempty(options.assess)&&strcmp(entries(k).Status,'COMPLETED')
            if ~isempty(tracker),tracker.phase('Assessment');end
            assessments{k}=options.assess(item,results{k},inner,k);
            entries(k).Assessment=assessments{k};
        end
    catch failure
        if mdemat.common.execution.isStopped(failure)
            entries(k).Status='PARTIAL';stopped=true;
        else
            entries(k).Status='FAILED';entries(k).Error=processError(failure);
        end
        entries(k).Seconds=toc(token);
        if ~stopped&&options.onFailure=="throw",rethrow(failure);end
    end
    entries(k).Seconds=toc(token);
    if ~isempty(tracker),tracker.accepted(nnz(strcmp({entries.Status},'COMPLETED')),[]);end
    if ~isempty(options.observer)
        options.observer(struct('Kind','case','Index',k,'Status',entries(k).Status),entries(k));
    end
    if ~isempty(control)&&strcmp(entries(k).Status,'COMPLETED')
        control.completedCase(struct('Kind','case','Index',k,'Time',[], ...
            'Status',entries(k).Status),results{k},entries(k));
    end
    if stopped||~isempty(control)&&control.StopRequested,stopped=true;break;end
end
statuses={entries.Status};status='COMPLETED';
if any(strcmp(statuses,'FAILED')),status='FAILED';
elseif stopped||any(strcmp(statuses,'PARTIAL')),status='PARTIAL';end
completed=strcmp(statuses,'COMPLETED');
if ~isempty(options.summary),tables=options.summary(assessments(completed));end
report=struct('Status',status,'Cases',entries,'RequestedCases',count, ...
    'CompletedCases',nnz(completed),'Seconds',toc(clock),'Reason','Completed');
if stopped,report.Reason='Cancelled';end
if strcmp(status,'PARTIAL')&&~stopped,report.Reason='IncompleteCase';end
if ~isempty(tracker),report.Runtime=tracker.finish(status);end
if ~isempty(control)
    control.recordStudy(results,tables,report);
    control.throwIfStopped();
end
end
