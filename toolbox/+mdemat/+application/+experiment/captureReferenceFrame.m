function frame=captureReferenceFrame(result,view,options)
%CAPTUREREFERENCEFRAME Capture one actual live comparison during execution.
% Ordinary resultFrame/resultViewData remain pure postprocessing. Only this
% execution boundary may call the reference sampler explicitly registered by
% the active mathematical producer. The emitted frame is plain numerical data.
arguments
    result (1,1) struct
    view (1,1) struct
    options.maxPoints (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxPoints,2)} = 12000
    options.sequence (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative} = 0
    options.previous (1,1) struct = struct()
end
clock=tic;sourceView=view;
if string(view.Kind)=="reference"&&isequal(view.Path,{'Details','References'})
    % A terminal/portable result already owns plain reference samples. The
    % execution supplier is gone; do not route its independent surface back
    % through the numeric view (which intentionally has no appended surface).
    frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=options.maxPoints, ...
        sequence=options.sequence,previous=options.previous);
    accepted=savedComparisonTime(result,view);
    assert(sameTime(frame.Data.Time,accepted),'mdemat:experiment:ReferenceTime', ...
        'A saved reference must represent the actual accepted numerical time.');
    reference=result.Details.References(view.Index);
    frame.Data.Note=string(reference.Label)+" · "+string(reference.Kind);frame.Note=frame.Data.Note;
    frame.Timings.SamplingSeconds=toc(clock)-frame.Timings.GeometrySeconds;
    return;
end
if string(view.Kind)=="reference"&&isfield(view,'ReferenceOf')&&strlength(view.ReferenceOf)>0
    presentation=mdemat.application.experiment.resultPresentation(result);
    index=find(string({presentation.Views.Id})==string(view.ReferenceOf),1);
    assert(~isempty(index),'mdemat:experiment:ResultReference','The reference needs its actual numerical source.');
    sourceView=presentation.Views(index);
end
data=mdemat.application.experiment.resultViewData(result,sourceView,maxPoints=options.maxPoints);
try
    compare=true;
    if ~isempty(data.Samples)
        if isfield(data.Samples,'Axes'),dimension=numel(data.Samples.Axes);
        else,dimension=size(data.Samples.Coordinates,1);end
        compare=dimension==1||string(view.Kind)=="reference";
    end
    if compare,data=sampleReferenceData(result,sourceView,data);end
catch failure
    if string(view.Kind)=="reference",rethrow(failure);end
    % An observer failure cannot discard an otherwise usable accepted field.
    control=mdemat.common.execution.currentControl();
    if ~isempty(control),control.noteObservation(failure);end
    data.Note=data.Note+" reference not updated: "+string(failure.identifier)+" "+string(failure.message);
end
if string(view.Kind)=="reference"
    id=string(view.ReferenceId);index=find(string({data.References.Id})==id,1);
    assert(~isempty(index),'mdemat:experiment:ResultReference', ...
        'No reference was retained or declared for this field and accepted time.');
    reference=data.References(index);data.Samples=reference.Samples;
    data.X=reference.X;data.Y=reference.Y;data.Time=reference.Time;
    data.Note=string(reference.Label)+" · "+string(reference.Kind);
    data.References=data.References([]);data.Scale="linear";
    count=numel(data.Y);if ~isempty(data.Samples),count=size(data.Samples.Values,2);end
    assert(count<=options.maxPoints,'mdemat:experiment:PlotBudget', ...
        'The genuine reference needs %d points to preserve its mesh; increase the display budget.',count);
end
frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=options.maxPoints, ...
    sequence=options.sequence,previous=options.previous,data=data);
frame.Timings.SamplingSeconds=toc(clock)-frame.Timings.GeometrySeconds;
end

function time=savedComparisonTime(result,view)
% Follow only plain named result fields to the declared numerical source.
% Actual State clocks, when available, remain the retainedTime authority.
source=struct();
if isfield(view,'ReferenceOf')&&strlength(string(view.ReferenceOf))>0
    presentation=mdemat.application.experiment.resultPresentation(result);
    index=find(string({presentation.Views.Id})==string(view.ReferenceOf),1);
    assert(~isempty(index),'mdemat:experiment:ResultReference','The saved reference needs its numerical source.');
    candidate=result;
    for key=reshape(presentation.Views(index).Path,1,[])
        if ~isstruct(candidate)||~isscalar(candidate)||~isfield(candidate,key{1}),candidate=[];break;end
        candidate=candidate.(key{1});
    end
    if isstruct(candidate)&&isscalar(candidate),source=candidate;end
end
time=retainedTime(result,source,false);
end
function yes=sameTime(a,b)
yes=isempty(a)&&isempty(b);
if isnumeric(a)&&isreal(a)&&isscalar(a)&&isfinite(a)&& ...
        isnumeric(b)&&isreal(b)&&isscalar(b)&&isfinite(b)
    if a==0||b==0
        yes=a==b;
    else
        yes=abs(a-b)<=32*eps(max([abs(a),abs(b)]));
    end
end
end
