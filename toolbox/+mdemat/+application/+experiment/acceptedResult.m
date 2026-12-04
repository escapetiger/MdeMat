function result=acceptedResult(owner,options)
%ACCEPTEDRESULT Borrow only the current driver's explicitly accepted sample.
%   This function is used synchronously at observation boundaries. It does
%   not copy or mutate a live state and never retains one beyond sampling.
arguments
    owner
    options.prepared (1,1) logical = false
end
result=[];control=mdemat.common.execution.currentControl();
if isempty(control),return;end
event=control.Boundary;
if options.prepared
    snapshot=control.samplePreparedValue();
    if isempty(fieldnames(snapshot)),return;end
    payload=snapshot.Value;event=snapshot.Event;
else
    if ~control.HasAcceptedResult||isempty(fieldnames(control.Snapshot)),return;end
    snapshot=control.Snapshot;if ~snapshot.Available,return;end
    payload=control.sampleSnapshotValue();
end
state=[];solution=payload;tables=control.Tables;
details=struct('Partial',true,'AcceptedBoundary',event,'StateAvailable',true);
if isfield(control.Visualization,'DisplayResolution')
    details.DisplayResolution=control.Visualization.DisplayResolution;
end
if isstruct(payload)&&isscalar(payload)&&all(isfield(payload,{'Version','Problem','Experiment','Tables','Solution','State'}))
    result=declarations(payload,control);return;
elseif isa(payload,'mdemat.custom.execution.State')
    state=payload;solution=[];
elseif string(owner.Definition.Family)=="ode"&&isnumeric(payload)&&isreal(payload)&& ...
        isvector(payload)&&numel(payload)<=8&&isfield(event,'Time')&&~isempty(event.Time)
    % A small spatial coefficient vector is not an ODE observation. Its
    % numerical owner publishes the physical Grid/Space snapshot afterwards.
    solution=struct('U',payload(:),'Time',event.Time);
end
meshType="notApplicable";
if isfield(owner.Parameters,'meshType'),meshType=string(owner.Parameters.meshType);end
result=mdemat.common.execution.exampleResult(string(owner.Definition.Family), ...
    string(owner.Definition.Id),meshType,state=state,solution=solution,tables=tables, ...
    report=struct('Status','PARTIAL','Time',event.Time),details=details);
result=declarations(result,control);
end
function result=declarations(result,control)
if ~isfield(control.Visualization,'ReferenceSampler'),return;end
source=control.Visualization.ReferenceSampler;
if isstruct(source)&&isscalar(source)&&isfield(source,'Fields')
    result.Details.ReferenceFields=string(source.Fields);
end
end
