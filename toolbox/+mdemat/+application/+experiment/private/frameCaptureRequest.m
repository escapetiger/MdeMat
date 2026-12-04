function [state,request]=frameCaptureRequest(state,time,event)
%FRAMECAPTUREREQUEST Find nodes reached by a genuine accepted numerical time.
% Merely asking does not consume a node: reduced states may still require
% physical recovery, and a failed sample must remain eligible for retry.
request=[];
if isfield(event,'Kind')&&~ismember(string(event.Kind),["prepared","accepted","sampled","solved","case"]),return;end
if state.Mode~="timeNodes"||state.RetentionLimitReached|| ...
        ~isnumeric(time)||~isreal(time)||~isscalar(time)||~isfinite(time)
    return;
end
process=[];method="";key=state.ProcessKey;
if isfield(event,'Method'),method=string(event.Method);end
if isfield(event,'ControlProcessId')&&~isempty(event.ControlProcessId)
    process=event.ControlProcessId;key="process:"+string(process);
elseif isfield(event,'Method')&&strlength(string(event.Method))>0
    method=string(event.Method);key="method:"+method;
end
% Match the clock's own floating-point scale, including tiny time units.
% A fixed EPS(1) would consume future nodes in sub-femtosecond problems.
rolledBack=false;
if ~isempty(state.LastTime)
    tolerance=32*eps(max(abs(time),abs(state.LastTime)));
    rolledBack=time<state.LastTime&& ...
        (time==0||state.LastTime==0||state.LastTime-time>tolerance);
end
newAccepted=isfield(event,'Kind')&&ismember(string(event.Kind),["prepared","accepted","sampled"]);
restart=state.Pass==0||key~=state.ProcessKey||state.CaseClosed&&newAccepted||rolledBack;
if restart
    state.Pass=state.Pass+1;state.ProcessKey=key;state.NextNode=1;state.CaseClosed=false;
    state.Passes(end+1)=struct('Pass',state.Pass,'ProcessId',process,'Method',method, ...
        'LastObservedTime',time,'CapturedNodeCount',0,'UnreachedTimes',state.RequestedTimes);
end
state.LastTime=time;state.Passes(end).LastObservedTime=time;
if isfield(event,'Kind')&&string(event.Kind)=="case",state.CaseClosed=true;end
indices=state.NextNode:numel(state.RequestedTimes);
requested=state.RequestedTimes(indices);
tolerance=32*eps(max(abs(time),abs(requested)));
% Zero is the exact initial endpoint, never a positive subnormal node.
reached=requested<=time|(time>0&requested>0&requested-time<=tolerance);
indices=indices(reached);
if isempty(indices),return;end
request=struct('Due',true,'RequestedTimes',state.RequestedTimes(indices),'NodeIndices',indices, ...
    'AcceptedTime',time,'Pass',state.Pass,'ProcessId',state.Passes(end).ProcessId, ...
    'Method',state.Passes(end).Method);
end
