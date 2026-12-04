function source=workerSourceState(operation,value)
%WORKERSOURCESTATE Process-local handoff of actually inspected source bytes.
% Only the dedicated dispatcher opens this scope. Numerical owners may
% inherit/commit their private runtime source state without accepting a
% caller-supplied snapshot or retaining any accepted result or State object.
% Store the invocation's START state: storing its final inspection instead
% would hide edits made during the run from the next cache reconciliation.
persistent current active
if isempty(active),active=false;current=[];end
if nargin<2,value=[];end
switch string(operation)
    case "begin"
        assert(~active,'mdemat:experiment:WorkerSourceScope','A worker source scope is already active.');
        validate(value);current=value;active=true;
    case "commit"
        if active&&~isempty(value),validate(value);current=value;end
    case "read"
        % Outside the owned dispatcher this operation exposes no baseline.
    case "end"
        current=[];active=false;
    otherwise
        error('mdemat:experiment:WorkerSourceOperation','Unknown internal source operation.');
end
source=[];if active,source=current;end
end

function validate(value)
assert(isstruct(value)&&isscalar(value)&&mdemat.utils.base.isPlainValue(value)&& ...
    all(isfield(value,{'Stamp','Snapshot','RequiresNewSession'}))&& ...
    isstruct(value.Snapshot)&&isscalar(value.Snapshot)&& ...
    isfield(value.Snapshot,'Production')&& ...
    isfield(value.Snapshot.Production,'Root'), ...
    'mdemat:experiment:WorkerSourceState','Only a plain inspected runtime source state may cross jobs.');
root=replace(string(value.Snapshot.Production.Root),'\','/');
expected=replace(string(mdemat.utils.environment.toolboxRoot()),'\','/');
if ispc,root=lower(root);expected=lower(expected);end
assert(root==expected,'mdemat:experiment:WorkerSourceRoot','The worker source baseline belongs to another toolbox.');
end
