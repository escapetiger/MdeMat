function [state,frame,retained]=retainCapturedFrame(state,frame,request)
%RETAINCAPTUREDFRAME Commit reached nodes only after successful real sampling.
% The byte limit is the cumulative WHOS storage of plain saved packets, not
% an estimate of the MATLAB process peak or of allocator working memory.
retained=false;
if isempty(request)||state.Mode~="timeNodes"||state.RetentionLimitReached,return;end
interpolated=isfield(request,'Interpolation')&&request.Interpolation;
support=[request.AcceptedTime,request.AcceptedTime];fraction=1;
if interpolated,support=request.SourceTimes;fraction=request.Fraction;end
policy="First available accepted endpoint at or after requested time; no temporal interpolation";
if interpolated,policy="Linear interpolation of paired physical samples; not high-order dense output";end
frame.Capture=struct('RequestedTimes',request.RequestedTimes, ...
    'AcceptedTime',request.AcceptedTime,'Pass',request.Pass,'ProcessId',request.ProcessId, ...
    'Method',request.Method,'Policy',policy,'ObservationTime',frame.Data.Time, ...
    'Interpolation',logical(interpolated),'SourceTimes',support,'Fraction',fraction);
validateCapturedTime(frame.Data.Time,frame.Capture);
assert(mdemat.utils.base.isPlainValue(frame),'mdemat:experiment:CaptureValue', ...
    'Captured frames must be plain numerical and metadata values.');
storage=whos('frame');
if numel(state.Frames)>=state.MaximumFrames||state.RetainedBytes+storage.bytes>state.MaximumBytes
    state.RetentionLimitReached=true;
    state.RetentionError="mdemat:experiment:CaptureMemoryLimit: Explicit observation frames exceeded " + ...
        "512 stored frames or 128 MiB of cumulative packet storage; remaining nodes were not retained. " + ...
        "Numerical integration continues unchanged.";
    return;
end
state.Frames{end+1,1}=frame;state.RetainedBytes=state.RetainedBytes+storage.bytes;
state.Records(end+1)=struct('Index',numel(state.Frames),'RequestedTimes',request.RequestedTimes, ...
    'AcceptedTime',request.AcceptedTime,'Pass',request.Pass,'ProcessId',request.ProcessId, ...
    'Method',request.Method,'Bytes',storage.bytes,'ObservationTime',frame.Data.Time, ...
    'Interpolation',logical(interpolated),'SourceTimes',support,'Fraction',fraction);
state.NextNode=request.NodeIndices(end)+1;
state.Passes(end).CapturedNodeCount=state.Passes(end).CapturedNodeCount+numel(request.NodeIndices);
state.Passes(end).UnreachedTimes=state.RequestedTimes(state.NextNode:end);
retained=true;
end
