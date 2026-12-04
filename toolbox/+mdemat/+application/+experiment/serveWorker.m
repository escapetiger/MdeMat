function serveWorker(directory)
%SERVEWORKER Sequential plain-MAT dispatcher in an owned numerical process.
%   Each job uses the existing ExperimentRun numerical owner. Only the cache
%   of an exact trusted ordinary entry can be cleared between jobs; shared
%   implementation/resource changes require a fresh dedicated process.
arguments
    directory (1,1) string
end
config=load(fullfile(directory,'request.mat'),'message');config=config.message;
assert(isstruct(config)&&isscalar(config)&&isfield(config,'Persistent')&&config.Persistent&& ...
    all(isfield(config,{'ParentPID','WorkerThreads','WorkingDirectory','Root'}))&& ...
    mdemat.utils.base.isPlainValue(config), ...
    'mdemat:experiment:WorkerSessionRequest','Invalid owned session configuration.');
assert(isfolder(config.WorkingDirectory),'mdemat:experiment:WorkerWorkingDirectory','The original working directory is unavailable.');
previousDirectory=pwd;previousPath=path;previousThreads=maxNumCompThreads();previousRng=rng;
guard=onCleanup(@()restoreEnvironment(previousDirectory,previousPath,previousThreads,previousRng));
cd(config.WorkingDirectory);maxNumCompThreads(config.WorkerThreads);
state="STARTING";job="";reason="";sequence=0;source=[];catalog=struct([]);lastState=[];
writeState();
try
    refresh();
    if source.RequiresNewSession,state="RESTART_REQUIRED";writeState();return;end
    % A user startup may already have cached an ordinary example before our
    % first source inspection. Verify only those actual loaded entries once.
    % Later jobs inherit the real baseline and clear only changed entries.
    loaded=replace(string(inmem('-completenames')),'\','/');
    entries=replace(string({catalog.AbsolutePath}),'\','/');
    if ispc,loaded=lower(loaded);entries=lower(entries);end
    cached=ismember(entries,loaded);
    if any(cached)
        probe=source;probe.SourceChanges=reshape(string({catalog(cached).RelativePath}),[],1);
        probe=mdemat.application.experiment.refreshRuntime(catalog,probe);
        source.RequiresNewSession=probe.RequiresNewSession;
        source.ClearedEntrypoints=probe.ClearedEntrypoints;
        source.RestartChanges=probe.RestartChanges;
        source.Diagnostics=probe.Diagnostics;
    end
    if source.RequiresNewSession,state="RESTART_REQUIRED";writeState();return;end
    workerSourceState("begin",source);
    sourceGuard=onCleanup(@()workerSourceState("end")); %#ok<NASGU>
    state="IDLE";writeState();
    while ~closing()
        pending=fullfile(directory,'pending.mat');
        if ~isfile(pending)
            if isempty(lastState)||toc(lastState)>2,writeState();end
            pause(.1);continue;
        end
        command=load(pending,'message');command=command.message;delete(pending);
        assert(isstruct(command)&&isscalar(command)&&all(isfield(command,{'JobId','Directory'}))&& ...
            mdemat.utils.base.isPlainValue(command)&&validIdentifier(command.JobId), ...
            'mdemat:experiment:WorkerCommand','Invalid reusable-worker command.');
        expected=fullfile(directory,'jobs',string(command.JobId));
        assert(samePath(command.Directory,expected)&&isfolder(expected), ...
            'mdemat:experiment:WorkerDirectory','A command must name its owned job directory.');
        job=string(command.JobId);state="RUNNING";writeState();
        % The numerical owner performs the mandatory full byte inspection
        % before invocation using the actual preceding job's START state.
        % Do not repeat the same full-tree scan in this dispatcher.
        % Restore the initial worker random stream before each independent
        % experiment. An example's explicit seed retains its own semantics.
        rng(previousRng);
        data=load(fullfile(expected,'request.mat'),'message');request=data.message;
        mdemat.application.experiment.runWorker(expected,reuseSession=true,sessionDirectory=directory, ...
            liveVisualization=field(request,'LiveVisualization',false), ...
            maxPlotPoints=field(request,'MaxPlotPoints',12000), ...
            visualizationInterval=field(request,'VisualizationInterval',.5));
        recoverIfUnconsumed(expected);
        source=workerSourceState("read");job="";
        if source.RequiresNewSession,state="RESTART_REQUIRED";writeState();break;end
        state="IDLE";writeState();
    end
    if closing()
        entries=dir(fullfile(directory,'jobs','*'));
        for entry=reshape(entries([entries.isdir]),1,[])
            if ismember(string(entry.name),[".",".."]),continue;end
            recoverIfUnconsumed(fullfile(entry.folder,entry.name));
        end
    end
    if state~="RESTART_REQUIRED",state="STOPPED";end
    reason="OwnerClosed";writeState();
catch failure
    reason=string(failure.identifier)+": "+string(failure.message);state="FAILED";writeState();
    if strlength(job)>0
        target=fullfile(directory,'jobs',job);
        if ~isfile(fullfile(target,'terminal.mat')),failedJob(target,failure.identifier,failure.message);end
    end
    rethrow(failure);
end

    function refresh()
        % Establish the real initial byte baseline. Each numerical owner
        % then verifies bytes at its own start and end; idle loops do not.
        [catalog,source]=mdemat.application.experiment.refreshExampleCatalog(source,force=true);
        source=mdemat.application.experiment.refreshRuntime(catalog,source);
    end
    function yes=closing()
        yes=~isfolder(directory)||isfile(fullfile(directory,'shutdown.request'))|| ...
            isfile(fullfile(directory,'abandon.request'));
    end
    function writeState()
        sequence=sequence+1;
        stamp="";if ~isempty(source),stamp=source.Stamp;end
        writeWorkerMessage(fullfile(directory,'session-state.mat'), ...
            struct('Schema','MdeMat.workerSessionState','Version','1.0.0', ...
            'Sequence',sequence,'State',state,'PID',feature('getpid'),'JobId',job, ...
            'SourceStamp',stamp,'Reason',reason));
        lastState=tic;
    end
    function recoverIfUnconsumed(target)
        if (~closing()&&~isfile(fullfile(target,'abandon.request')))|| ...
                isfile(fullfile(target,'consumed.request'))||~isfile(fullfile(target,'terminal.mat')),return;end
        options=fullfile(directory,'session-options.mat');
        if ~isfile(options),return;end
        options=load(options,'message');recovery=string(options.message.RecoveryDirectory);
        if ~isfolder(recovery),mkdir(recovery);end
        [~,identifier]=fileparts(target);
        copyfile(fullfile(target,'terminal.mat'),fullfile(recovery,string(identifier)+".mat"));
    end
end

function failedJob(directory,identifier,message)
if ~isfolder(directory),mkdir(directory);end
error=struct('Identifier',identifier,'Message',message,'Report',string(identifier)+": "+string(message),'Stack',struct([]));
terminal=struct('Schema','MdeMat.workerTerminal','Version','1.0.0','State','FAILED', ...
    'Result',[],'PartialResult',[],'ObservationReport',struct('Status','FAILED','Reason',identifier), ...
    'Error',error,'Progress',struct(),'Log',string(message),'ObservationErrors',strings(0,1), ...
    'ElapsedSeconds',0,'HasFigures',false,'PID',feature('getpid'),'SerializationSeconds',0, ...
    'WorkerBodySeconds',0,'ComputationThreads',maxNumCompThreads(),'WorkingDirectory',string(pwd));
writeWorkerMessage(fullfile(directory,'terminal.mat'),terminal);
end
function value=field(record,name,fallback)
value=fallback;if isfield(record,name),value=record.(name);end
end
function yes=validIdentifier(value)
yes=(ischar(value)||isstring(value))&&isscalar(string(value))&& ...
    ~isempty(regexp(char(string(value)),'^[A-Za-z0-9_-]{1,96}$','once'));
end
function yes=samePath(first,second)
first=string(java.io.File(char(first)).getCanonicalPath());second=string(java.io.File(char(second)).getCanonicalPath());
if ispc,yes=strcmpi(first,second);else,yes=first==second;end
end
function restoreEnvironment(directory,search,threads,stream)
if isfolder(directory),cd(directory);end
path(search);maxNumCompThreads(threads);rng(stream);
end
