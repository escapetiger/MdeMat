classdef WorkerSession < handle
    %WORKERSESSION Own one reusable numerical MATLAB process for a GUI.
    %   The session owns transport and process lifetime, not an accepted
    %   numerical clock. Each submitted ExperimentRun retains its own result
    %   and cancellation state. No Python, HTTP or parallel pool is used.
    properties (SetAccess=private)
        State (1,1) string = "STOPPED"
        PID (1,1) double = NaN
        Directory (1,1) string = ""
        RecoveryDirectory (1,1) string = ""
        WorkerThreads (1,1) double = 1
        ActiveJob (1,1) string = ""
        Message (1,1) string = ""
        Closed (1,1) logical = false
        Process = []
        PollErrors (:,1) string = strings(0,1)
    end
    properties (Dependent,SetAccess=private)
        IsRunning
        IsReady
    end
    properties (Access=private)
        StateSequence (1,1) double = -1
    end
    methods
        function obj=WorkerSession(options)
            arguments
                options.workerThreads (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1
            end
            assert(options.workerThreads<=256,'mdemat:experiment:WorkerThreads', ...
                'WorkerThreads must not exceed 256.');
            obj.WorkerThreads=options.workerThreads;
        end
        function start(obj)
            assert(~obj.Closed,'mdemat:experiment:WorkerSessionClosed','Create a new session after closing this owner.');
            if obj.IsRunning,return;end
            assert(strlength(obj.ActiveJob)==0,'mdemat:experiment:WorkerSessionBusy','A submitted job has not been consumed.');
            % A launcher may exit between a GUI status probe and SUBMIT.
            % Preserve unconsumed accepted terminals and reclaim its owned
            % transport before replacing Directory. On failure these old
            % paths remain attached to this owner for retry/inspection.
            if strlength(obj.Directory)>0&&isfolder(obj.Directory)
                recoverTerminals(obj.Directory,obj.RecoveryDirectory);
                rmdir(obj.Directory,'s');
            end
            obj.Directory="";
            obj.State="STARTING";obj.Message="Starting a reusable numerical MATLAB process.";
            request=struct('Persistent',true,'ParentPID',feature('getpid'), ...
                'WorkerThreads',obj.WorkerThreads,'WorkingDirectory',string(pwd));
            [obj.Process,directory]=launchExperimentWorker(request);
            obj.Directory=string(directory);
            obj.RecoveryDirectory=fullfile(string(tempdir),'MdeMat-recovered',string(java.util.UUID.randomUUID().toString()));
            writeWorkerMessage(fullfile(obj.Directory,'session-options.mat'), ...
                struct('RecoveryDirectory',obj.RecoveryDirectory));
            obj.StateSequence=-1;obj.PID=NaN;
        end
        function [directory,process]=submit(obj,request)
            assert(~obj.Closed,'mdemat:experiment:WorkerSessionClosed','The session has been closed.');
            if ~obj.IsRunning,obj.start();end
            obj.poll();
            assert(~ismember(obj.State,["RESTART_REQUIRED","FAILED","STOPPING"]), ...
                'mdemat:experiment:WorkerSessionRestart','Start a fresh numerical session before submitting another job. %s',obj.Message);
            assert(strlength(obj.ActiveJob)==0,'mdemat:experiment:WorkerSessionBusy', ...
                'Consume the current accepted result before submitting another job.');
            assert(isstruct(request)&&isscalar(request)&&mdemat.utils.base.isPlainValue(request)&& ...
                all(isfield(request,{'Id','Parameters','SourceStamp','ParentPID','WorkerThreads','WorkingDirectory'})), ...
                'mdemat:experiment:WorkerRequest','Supply a trusted plain example request.');
            validateattributes(request.WorkerThreads,{'double'},{'scalar','real','finite','positive','integer','<=',256});
            identifier=string(java.util.UUID.randomUUID().toString());
            directory=fullfile(obj.Directory,'jobs',identifier);mkdir(directory);
            request.Schema='MdeMat.workerRequest';request.Version='1.0.0';
            request.Root=string(mdemat.utils.environment.toolboxRoot());
            request.SessionDirectory=obj.Directory;request.JobId=identifier;
            % A reusable worker never owns GUI figures. The GUI receives
            % actual accepted samples and owns every displayed graphics handle.
            writeWorkerMessage(fullfile(directory,'request.mat'),request);
            try
                writeWorkerMessage(fullfile(obj.Directory,'pending.mat'), ...
                    struct('JobId',identifier,'Directory',string(directory)));
            catch failure
                if isfolder(directory),rmdir(directory,'s');end
                rethrow(failure);
            end
            obj.ActiveJob=identifier;obj.WorkerThreads=request.WorkerThreads;
            obj.State="RUNNING";obj.Message="A numerical job is queued in the dedicated MATLAB process.";
            process=obj.Process;
        end
        function poll(obj)
            % No timer lives here. The GUI's one service clock calls this.
            if strlength(obj.Directory)==0,return;end
            file=fullfile(obj.Directory,'session-state.mat');
            if isfile(file)
                try
                    value=load(file,'message');state=value.message;
                    assert(isstruct(state)&&isscalar(state)&& ...
                        all(isfield(state,{'Schema','Version','Sequence','State','PID','Reason'}))&& ...
                        string(state.Schema)=="MdeMat.workerSessionState"&&string(state.Version)=="1.0.0"&& ...
                        mdemat.utils.base.isPlainValue(state), ...
                        'mdemat:experiment:WorkerProtocol','Invalid reusable-worker state.');
                    if state.Sequence>obj.StateSequence
                        obj.StateSequence=state.Sequence;obj.PID=state.PID;
                        obj.State=string(state.State);obj.Message=string(state.Reason);
                    end
                catch failure
                    entry=string(failure.identifier)+": "+string(failure.message);
                    if isempty(obj.PollErrors)||obj.PollErrors(end)~=entry
                        obj.PollErrors(end+1,1)=entry;
                        if numel(obj.PollErrors)>32,obj.PollErrors=obj.PollErrors(end-31:end);end
                    end
                end
            end
            if ~obj.IsRunning
                if obj.Closed,obj.State="STOPPED";
                elseif ~ismember(obj.State,["FAILED","RESTART_REQUIRED"])
                    obj.State="FAILED";obj.Message="The reusable MATLAB process exited unexpectedly.";
                end
            end
        end
        function consumed(obj,identifier)
            identifier=string(identifier);
            if obj.ActiveJob==identifier,obj.ActiveJob="";end
            directory=fullfile(obj.Directory,'jobs',identifier);
            if isfile(fullfile(directory,'consumed.request'))
                try,rmdir(directory,'s');catch,end
            end
            obj.poll();
        end
        function abandon(obj,identifier)
            identifier=string(identifier);directory=fullfile(obj.Directory,'jobs',identifier);
            if isfolder(directory)
                writeWorkerMessage(fullfile(directory,'abandon.request'),struct('Requested',true));
            end
            if obj.ActiveJob==identifier,obj.ActiveJob="";end
        end
        function close(obj)
            if obj.Closed,return;end
            obj.Closed=true;
            if strlength(obj.Directory)>0&&isfolder(obj.Directory)
                try
                    writeWorkerMessage(fullfile(obj.Directory,'shutdown.request'),struct('Requested',true));
                    writeWorkerMessage(fullfile(obj.Directory,'abandon.request'),struct('Requested',true));
                catch failure
                    if isfolder(obj.Directory)
                        obj.PollErrors(end+1,1)=string(failure.identifier)+": "+string(failure.message);
                    end
                end
            end
            if obj.IsRunning
                obj.State="STOPPING";
            else
                obj.State="STOPPED";
                recoverTerminals(obj.Directory,obj.RecoveryDirectory);
                if isfolder(obj.Directory),try,rmdir(obj.Directory,'s');catch,end;end
            end
        end
        function value=get.IsRunning(obj)
            value=~isempty(obj.Process)&&obj.Process.isAlive();
        end
        function value=get.IsReady(obj)
            value=obj.IsRunning&&obj.State=="IDLE"&&strlength(obj.ActiveJob)==0&&~obj.Closed;
        end
        function delete(obj)
            obj.close();
        end
    end
end

function recoverTerminals(directory,recovery)
if strlength(directory)==0||~isfolder(directory),return;end
files=dir(fullfile(directory,'jobs','*','terminal.mat'));
for file=reshape(files,1,[])
    if isfile(fullfile(file.folder,'consumed.request')),continue;end
    assert(strlength(recovery)>0,'mdemat:experiment:WorkerRecoveryDirectory', ...
        'An unconsumed terminal must have an owned recovery directory before transport cleanup.');
    if ~isfolder(recovery),mkdir(recovery);end
    [~,identifier]=fileparts(file.folder);
    copyfile(fullfile(file.folder,file.name),fullfile(recovery,string(identifier)+".mat"));
end
end
