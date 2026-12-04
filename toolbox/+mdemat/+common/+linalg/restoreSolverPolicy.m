function [policy,identity]=restoreSolverPolicy(record,options)
%RESTORESOLVERPOLICY Read numeric solver controls and rebound roles.
% Prototype inputs are explicit trusted runtime data, never saved code.
% Auto selection is deferred until an actual stage matrix is available.
arguments
    record
    options.prototype=[]
    options.policyPrototype=[]
end
[~,live]=mdemat.common.linalg.linearPolicyData(record);
if live,invalid();end
identity=[];trustedRuntime=false;
if ~isstruct(record)||~isscalar(record),invalid();end
if isfield(record,'Format')
    if ~strcmp(record.Format,'mdemat.linearSolverPolicy'),invalid();end
    if isequal(record.Version,1)
        fields(record,{'Format','Version','Identity','Policy'});needsPrototype=false;
    elseif isequal(record.Version,2)
        fields(record,{'Format','Version','Identity','Policy','RequiresPrototype'});
        if ~islogical(record.RequiresPrototype)||~isscalar(record.RequiresPrototype),invalid();end
        needsPrototype=record.RequiresPrototype;
    else,invalid();end
    identity=record.Identity;fields(identity,{'Class','Method','Version','Parameters'});
    if ~ischar(identity.Class)||~isrow(identity.Class)||~isscalar(string(identity.Method))||~isequal(identity.Version,1),invalid();end
    ids=["direct","gmres","pcg","fgmres","minres","symmlq","bicgstab","bicgstabl","cgs","tfqmr"];
    names=["Direct","Gmres","Pcg","FlexibleGmres","Minres","Symmlq","Bicgstab","Bicgstabl","Cgs","Tfqmr"];
    index=find(ids==string(identity.Method),1);expected="";
    if ~isempty(index),expected="mdemat.common.linalg."+names(index)+"Solver";end
    unknown=string(identity.Class)~=expected;
    if ~isempty(options.prototype)
        prototype=options.prototype;
        if ~isa(prototype,'mdemat.common.linalg.LinearSolver'),mismatch();end
        actual=mdemat.common.linalg.describeSolver(prototype);
        if record.Version==2
            if ~isequaln(actual,record),mismatch();end
        elseif ~isequaln(mdemat.common.linalg.linearPolicyData(prototype.identity()),identity)|| ...
                ~isequaln(mdemat.common.linalg.linearPolicyData(prototype.settings()),record.Policy)
            mismatch();
        end
        policy=prototype.settings();trustedRuntime=true;
    elseif ~isempty(options.policyPrototype)&&~unknown
        policy=mdemat.common.linalg.linearSolverPolicy(options.policyPrototype);
        % A trusted unresolved auto policy may describe the saved selected
        % builtin without A. The caller still keeps auto for future binding.
        if policy.method=="auto",policy.method=string(identity.Method);end
        data=mdemat.common.linalg.linearPolicyData(policy);
        expectedIdentity=struct('Class',char(expected),'Method',policy.method,'Version',1,'Parameters',data);
        if ~isequaln(data,record.Policy)||~isequaln(expectedIdentity,identity),mismatch();end
        trustedRuntime=true;
    elseif needsPrototype||unknown
        mismatch();
    else
        policy=mdemat.common.linalg.linearSolverPolicy(record.Policy);
        if ~isequaln(policy,record.Policy)||string(identity.Method)~=policy.method||~isequaln(identity.Parameters,policy),invalid();end
    end
elseif isfield(record,'version')
    fields(record,{'version','settings'});
    if ~isequal(record.version,3)&&~isequal(record.version,4),invalid();end
    names={'nnzTh','condTh','maxIter','tol','restart','recordHash','method','preconditioner','absoluteTolerance'};
    if record.version==4,names{end+1}='luPivotTolerance';end
    fields(record.settings,names);policy=mdemat.common.linalg.linearSolverPolicy(record.settings);
elseif isfield(record,'options')
    fields(record,{'nnzTh','condTh','options'});fields(record.options,{'maxIter','tol','restart'});
    patch=record.options;patch.nnzTh=record.nnzTh;patch.condTh=record.condTh;
    policy=mdemat.common.linalg.linearSolverPolicy(patch);
else
    if ~isempty(options.policyPrototype)
        candidate=mdemat.common.linalg.linearSolverPolicy(options.policyPrototype);
    elseif isa(options.prototype,'mdemat.common.linalg.LinearSolver')
        candidate=options.prototype.settings();
    else,candidate=[];end
    if ~isempty(candidate)&&isequaln(mdemat.common.linalg.linearPolicyData(candidate),record)
        policy=candidate;trustedRuntime=true;
    else,policy=mdemat.common.linalg.linearSolverPolicy(record);end
end
if ~trustedRuntime
    for key={'M1','M2','left','right','initial'}
        if ~isnumeric(policy.(key{1}))&&~isempty(policy.(key{1})),mismatch();end
    end
end
end
function fields(value,names)
if ~isstruct(value)||~isscalar(value)||~isequal(sort(fieldnames(value)),sort(names(:))),invalid();end
end
function invalid(),error('mdemat:linalg:InvalidPolicy','Invalid or unsupported numeric linear policy.');end
function mismatch(),error('mdemat:linalg:PolicyIdentity','Runtime bindings and unknown concrete types require their exact trusted prototype.');end
