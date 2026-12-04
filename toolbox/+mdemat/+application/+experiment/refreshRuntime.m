function source=refreshRuntime(catalog,source,root)
%REFRESHRUNTIME Reconcile saved source with the idle dispatcher's loaded code.
%   Only ordinary declared example entrypoints can be locally invalidated.
%   Shared functions, private implementations, configurations, basis resources
%   and native code require a new MATLAB process, even if not loaded yet.
%   ROOT is the trusted toolbox root; tests may supply an owned fixture root.
arguments
    catalog struct
    source (1,1) struct
    root (1,1) string = string(mdemat.utils.environment.toolboxRoot())
end
assert(isempty(mdemat.common.execution.currentControl()), ...
    'mdemat:experiment:RefreshWhileRunning','Runtime source reconciliation must wait until the numerical owner releases its accepted-state scope.');
root=canonical(root);
source.ClearedEntrypoints=strings(0,1);source.RestartChanges=strings(0,1);
changed=reshape(string(source.SourceChanges),[],1);
paths=replace(reshape(string({catalog.RelativePath}),[],1),'\','/');
entries=zeros(0,1);
dataPaths=strings(0,1);
for item=reshape(catalog,1,[])
    if isfield(item,'Source')&&isfield(item.Source,'DefaultFile')&&strlength(item.Source.DefaultFile)>0
        dataPaths(end+1,1)=replace(extractAfter(item.Source.DefaultFile,strlength(root)+1),'\','/');
    end
end

for index=1:numel(changed)
    relative=replace(changed(index),'\','/');
    if relative=="resources/experiments.json",continue;end
    if ismember(relative,dataPaths),continue;end
    match=find(paths==relative);
    ordinary=numel(match)==1&&startsWith(relative,"examples/")&&endsWith(relative,".m")&& ...
        ~ismember(relative,replace(string(source.ClassChanges),'\','/'));
    if ordinary
        entries(end+1,1)=match; %#ok<AGROW> Bounded by the declared catalogue.
    else
        source.RestartChanges(end+1,1)=relative; %#ok<AGROW> Bounded by changed source files.
    end
end
% A mixed change cannot partly hot-apply a new implementation. The process
% exits without clearing functions that an unmodified caller may still own.
if source.RequiresNewSession||~isempty(source.RestartChanges)
    source.RequiresNewSession=true;
    if ~isempty(source.RestartChanges)
        source.Diagnostics(end+1,1)="Shared implementations or numerical resources changed. Restart the dedicated MATLAB process: "+join(source.RestartChanges,', ');
    end
    return;
end
for match=reshape(unique(entries,'stable'),1,[])
    entry=catalog(match);
    try
        relative=paths(match);expected=canonical(fullfile(root,relative));actual=canonical(string(entry.AbsolutePath));
        [~,stem,extension]=fileparts(actual);name=string(entry.Name);
        assert(isscalar(name)&&~isempty(regexp(char(name),'^[A-Za-z][A-Za-z0-9_]*$','once'))&& ...
            name==string(stem)&&string(extension)==".m"&&samePath(actual,expected)&& ...
            startsWith(normalize(actual),normalize(root)+"/")&&isfile(actual), ...
            'mdemat:experiment:EntrypointIdentity','The changed entry must be an existing ordinary function inside the trusted catalogue root.');
        invalidate(name,actual);
        source.ClearedEntrypoints(end+1,1)=name;
    catch failure
        source.RequiresNewSession=true;
        source.RestartChanges(end+1,1)=paths(match);
        source.Diagnostics(end+1,1)="The entry cache could not be updated safely. Restart the dedicated MATLAB process: "+paths(match)+" "+string(failure.identifier)+" "+string(failure.message);
    end
end
end

function invalidate(name,file)
previous=path;guard=onCleanup(@()path(previous));
addpath(fileparts(file),'-begin');rehash;
assert(samePath(string(which(char(name))),file), ...
    'mdemat:experiment:EntrypointShadowed','The changed entry does not resolve to its trusted source file.');
assert(~mislocked(char(name)),'mdemat:experiment:EntrypointLocked','A locked entry requires a new MATLAB process.');
% Function-form CLEAR accepts only this validated identifier. It executes no
% text, clears no class/shared helper and never uses global CLEAR FUNCTIONS.
clear(char(name));
loaded=normalize(string(inmem('-completenames')));
assert(~any(loaded==normalize(file)), ...
    'mdemat:experiment:EntrypointInUse','The prior entry remains loaded; require a new process rather than publish a false execution identity.');
rehash;
assert(samePath(string(which(char(name))),file), ...
    'mdemat:experiment:EntrypointShadowed','The new invocation must resolve to the same trusted entry file.');
end
function value=canonical(value)
if ~java.io.File(char(value)).isAbsolute(),value=fullfile(string(pwd),value);end
value=string(java.io.File(char(value)).getCanonicalPath());
end
function value=normalize(value)
value=replace(string(value),'\','/');if ispc,value=lower(value);end
end
function yes=samePath(first,second)
yes=normalize(first)==normalize(second);
end
