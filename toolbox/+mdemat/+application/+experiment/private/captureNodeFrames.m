function [state,frames]=captureNodeFrames(state,current,request,result,view,interpolation)
%CAPTURENODEFRAMES Reuse the owner's declared physical observation contract.
% Only two endpoint sample packets are kept between requested nodes. Mutable
% numerical workspaces are neither copied nor retained. Exact references are
% evaluated at observation time; they are never linearly interpolated.
frames=cell(0,1);previous=state.PreviousFrame;
if state.PreviousPass~=state.Pass,previous=struct();end
linear=string(interpolation)=="linearSamples"&& ...
    ismember(string(view.Kind),["fem","fdm","kinetic"])&& ...
    ~isempty(fieldnames(previous))&&previous.ViewId==current.ViewId&& ...
    previous.GeometryId==current.GeometryId&& ...
    ~isempty(previous.Data.Samples)&&~isempty(current.Data.Samples)&& ...
    previous.Data.Time<current.Data.Time;
if ~isempty(request)
    if linear
        for index=1:numel(request.NodeIndices)
            one=request;one.NodeIndices=request.NodeIndices(index);
            one.RequestedTimes=request.RequestedTimes(index);time=one.RequestedTimes;
            frame=current;frame.Sequence=current.Sequence+numel(frames);
            if time>previous.Data.Time&&time<current.Data.Time
                fraction=(time-previous.Data.Time)/(current.Data.Time-previous.Data.Time);
                data=current.Data;data.Time=time;
                data.Samples.Values=(1-fraction)*previous.Data.Samples.Values+fraction*current.Data.Samples.Values;
                data.References=data.References([]);
                if isfield(data.Samples,'Axes'),dimension=numel(data.Samples.Axes);
                else,dimension=size(data.Samples.Coordinates,1);end
                if dimension==1&&(~isempty(current.Data.References)||isfield(result.Details,'ReferenceFields'))
                    data=sampleReferenceData(result,view,data);
                end
                data.Note=data.Note+" Linear interpolation of physical samples between accepted times "+ ...
                    string(previous.Data.Time)+" and "+string(current.Data.Time)+"; not dense ODE output.";
                sampled=mdemat.application.experiment.resultFrame(result,view,data=data, ...
                    sequence=frame.Sequence,previous=current);
                frame.Data=sampled.Data;frame.Note=sampled.Note;frame.Timings=sampled.Timings;
                one.Interpolation=true;one.SourceTimes=[previous.Data.Time,current.Data.Time];one.Fraction=fraction;
            elseif time==previous.Data.Time
                frame=previous;frame.Sequence=current.Sequence+numel(frames);
                one.AcceptedTime=previous.Data.Time;
            end
            [state,frame,retained]=retainCapturedFrame(state,frame,one);
            if retained,frames{end+1,1}=frame;end %#ok<AGROW>
            if state.RetentionLimitReached,break;end
        end
    else
        [state,current,retained]=retainCapturedFrame(state,current,request);
        if retained,frames={current};end
    end
end
% Store the actual endpoint, never a synthetic observation as later support.
if string(interpolation)=="linearSamples"
    if isfield(current,'Capture'),current=rmfield(current,'Capture');end
    state.PreviousFrame=current;state.PreviousPass=state.Pass;
end
end
