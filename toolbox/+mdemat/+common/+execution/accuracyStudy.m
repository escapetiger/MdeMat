function result=accuracyStudy(cases,solveCase,options)
%ACCURACYSTUDY Explicit spatial, temporal or coupled refinement experiment.
%   [record,report]=solveCase(item,index) supplies physical L1/L2/LInf errors,
%   H, Dt, Dofs and Time. ControlL1/ControlL2/ControlLInf measure changes
%   under an independently refined complementary discretization/reference.
%   This scheduler neither constructs a mesh nor interprets a physical state.
%   Completion is distinct from verified isolation or a proven asymptotic order.
arguments
    cases (1,:) struct
    solveCase (1,1) function_handle
    options.mode (1,1) string {mustBeMember(options.mode,["space","time","joint"])} = "space"
    options.stationary (1,1) logical = false
    options.controlFraction (1,1) double {mustBePositive,mustBeFinite,mustBeLessThan(options.controlFraction,1)} = .1
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
end
if numel(cases)<2||~all(isfield(cases,{'H','Dt'}))
    error('mdemat:study:Refinement','Supply at least two explicit cases with H and Dt.');
end
h=[cases.H].';dt=[cases.Dt].';
validateattributes(h,{'double'},{'column','positive','finite'});
validateattributes(dt,{'double'},{'column','nonnegative','finite'});
switch options.mode
    case "space"
        valid=all(diff(h)<0)&&all(dt==dt(1));axis=h;
    case "time"
        valid=~options.stationary&&all(h==h(1))&&all(dt>0)&&all(diff(dt)<0);axis=dt;
    case "joint"
        valid=~options.stationary&&all(diff(h)<0)&&all(dt>0)&&all(diff(dt)<0);axis=h;
end
if ~valid||options.stationary&&any(dt~=0)||~options.stationary&&any(dt<=0)
    error('mdemat:study:Refinement','Space fixes dt, time fixes h, joint refines both; stationary dt is zero.');
end
study=mdemat.common.execution.Study(cases,@runCase,runtime=options.runtime);
stopping=[];
try
    [records,~,report]=study.run();
catch failure
    if ~mdemat.common.execution.isStopped(failure),rethrow(failure);end
    records=study.Results;report=study.Report;stopping=failure;
end
completed=strcmp({report.Cases.Status},'COMPLETED');
records=records(completed);h=h(completed);dt=dt(completed);axis=axis(completed);
count=numel(records);errors=zeros(count,3);controls=NaN(count,3);dofs=zeros(count,1);times=dofs;
for k=1:count
    value=records{k};errors(k,:)=[value.L1,value.L2,value.LInf];
    dofs(k)=value.Dofs;times(k)=value.Time;
    if all(isfield(value,{'ControlL1','ControlL2','ControlLInf'}))
        controls(k,:)=[value.ControlL1,value.ControlL2,value.ControlLInf];
    end
end
isolated=all(controls<=options.controlFraction*errors,2);
if options.stationary,isolated=true(count,1);end
if options.mode=="joint",isolated=false(count,1);end
orders=NaN(count,3);
if count>1
    rates=mdemat.utils.analyze.convergenceRates(axis,errors);
    orders(2:end,:)=rates.LocalRates;
end
accuracy=table((1:count).',h,dt,dofs,times,errors(:,1),errors(:,2),errors(:,3), ...
    orders(:,1),orders(:,2),orders(:,3),controls(:,1),controls(:,2),controls(:,3),isolated, ...
    'VariableNames',{'Level','H','Dt','Dofs','Time','L1','L2','LInf','L1Order','L2Order', ...
    'LInfOrder','ControlL1','ControlL2','ControlLInf','IsolationPassed'});
axisName="h";if options.mode=="time",axisName="dt";end
accuracy.Properties.UserData=struct('Mode',options.mode,'RateAxis', ...
    axisName,'ControlFraction',options.controlFraction, ...
    'IsolationApplicable',~options.stationary&&options.mode~="joint", ...
    'Interpretation','Observed rates; step-halving is empirical; joint rates describe a path, not independent orders');
report.ScientificStatus="CONTROLLED";
if ~all(isolated),report.ScientificStatus="UNRESOLVED_CONTAMINATION";end
if options.mode=="joint",report.ScientificStatus="JOINT_PATH_MEASURED";end
if strcmp(report.Status,'PARTIAL'),report.ScientificStatus="PARTIAL_STUDY";
elseif ~strcmp(report.Status,'COMPLETED'),report.ScientificStatus="NUMERICAL_FAILURE";end
report.Mode=options.mode;report.Stationary=options.stationary;
result=struct('Version','1.0.0','Tables',struct('Accuracy',accuracy),'Report',report,'Cases',cases,'Results',{records});
control=mdemat.common.execution.currentControl();
if ~isempty(control),control.publishTables(result.Tables);end
if ~isempty(stopping),rethrow(stopping);end

    function [value,inner]=runCase(item,index)
        [value,inner]=solveCase(item,index);
        required={'H','Dt','Dofs','Time','L1','L2','LInf'};
        if ~isstruct(value)||~isscalar(value)||~all(isfield(value,required))
            error('mdemat:study:Assessment','Each case must return a scalar physical-error record.');
        end
        for name=required
            validateattributes(value.(name{1}),{'numeric'},{'real','scalar','finite','nonnegative'});
        end
        if value.H~=item.H||value.Dt~=item.Dt
            error('mdemat:study:ScaleMismatch','The reported scales must equal the explicit study case.');
        end
        for name={'ControlL1','ControlL2','ControlLInf'}
            if isfield(value,name{1})
                validateattributes(value.(name{1}),{'numeric'},{'real','scalar','finite','nonnegative'});
            end
        end
    end
end
