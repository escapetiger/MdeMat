function result=captureReferenceResult(result,options)
%CAPTUREREFERENCERESULT Retain bounded plain references before execution ends.
% Call while the numerical producer's RunControl scope is still active. The
% ordinary saved-result renderer never calls this function or a callback.
% Angular distributions remain on demand: the last selected direction may be
% retained, but no complete phase-space tensor is generated for a report.
arguments
    result (1,1) struct
    options.maxPoints double = []
    options.source (1,1) struct = struct()
end
% Snapshot the producer's actual numerical observation time while its
% trusted accepted-state clock is still bound. This plain inspection label
% survives a portable state snapshot, which deliberately has no runtime
% clock. Never infer the numerical time from a reference packet or history.
time=retainedTime(result,struct(),false);
if ~isempty(time),result.Details.AcceptedTime=time;end
control=mdemat.common.execution.currentControl();source=options.source;selectedReference=[];
if isempty(options.maxPoints)
    options.maxPoints=12000;
    if ~isempty(control)&&isfield(control.Visualization,'ReferencePointBudget')
        options.maxPoints=control.Visualization.ReferencePointBudget;
    end
end
validateattributes(options.maxPoints,{'double'},{'scalar','real','finite','integer','>=',2}, ...
    'captureReferenceResult','maxPoints');
if isempty(fieldnames(source))
    if isempty(control)||~isfield(control.Visualization,'ReferenceSampler'),return;end
    source=control.Visualization.ReferenceSampler;
end
if ~isempty(control)&&isfield(control.Visualization,'LastReference'),selectedReference=control.Visualization.LastReference;end
if isempty(source)||~isstruct(source)||~isscalar(source)||~isfield(source,'Fields'),return;end
fields=string(source.Fields);
if isfield(source,'FinalFields'),fields=string(source.FinalFields);
else,fields=fields(fields~="Distribution");end
if isempty(fields)&&isempty(selectedReference),return;end
presentation=mdemat.application.experiment.resultPresentation(result);capturedTargets=strings(1,0);
retained=struct('Id',{},'Label',{},'Kind',{},'Time',{},'Samples',{},'X',{},'Y',{},'TargetViewId',{},'Style',{},'NumericStyle',{});
if isfield(result.Details,'References')&&isstruct(result.Details.References),retained=result.Details.References;end
for view=presentation.Views
    if ~ismember(view.Kind,["fem","fdm","kinetic","profile","trajectory"])||~ismember(view.Field,fields),continue;end
    if view.Field=="Distribution"&&(~isfield(source,'FinalDirections')||~ismember(view.Index,source.FinalDirections)),continue;end
    try
        data=mdemat.application.experiment.resultViewData(result,view,maxPoints=options.maxPoints);
        data=sampleReferenceData(result,view,data,source);
        for packet=data.References
            capturedTargets(end+1)=string(packet.TargetViewId); %#ok<AGROW>
            index=find(string({retained.Id})==string(packet.Id),1);
            if isempty(index),retained(end+1)=packet;else,retained(index)=packet;end %#ok<AGROW>
        end
    catch failure
        if ~isempty(control),control.noteObservation(failure);end
        if ~isfield(result.Details,'ReferenceErrors'),result.Details.ReferenceErrors=strings(0,1);end
        result.Details.ReferenceErrors(end+1,1)=string(failure.identifier)+": "+string(failure.message);
    end
end
% A user-selected angular slice is already bounded and truly sampled. Keep
% that packet when its target still exists; never sample all other directions.
if isstruct(selectedReference)&&isscalar(selectedReference)&&isfield(selectedReference,'TargetViewId')&& ...
        ~ismember(string(selectedReference.TargetViewId),capturedTargets)
    selected=find(string({presentation.Views.Id})==string(selectedReference.TargetViewId),1);
    if ~isempty(selected)
        try
            view=presentation.Views(selected);
            data=mdemat.application.experiment.resultViewData(result,view,maxPoints=options.maxPoints);
            data=sampleReferenceData(result,view,data,source);
            for packet=data.References
                index=find(string({retained.Id})==string(packet.Id),1);
                if isempty(index),retained(end+1)=packet;else,retained(index)=packet;end %#ok<AGROW>
            end
        catch failure
            if ~isempty(control),control.noteObservation(failure);end
        end
    end
end
if ~isempty(retained),result.Details.References=retained;end
end
