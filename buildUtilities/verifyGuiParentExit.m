function report=verifyGuiParentExit(options)
%VERIFYGUIPARENTEXIT Kill only an owned GUI-host surrogate and verify recovery.
%   This Windows verifier launches an independent MATLAB host, waits for a
%   genuine accepted heat frame, then terminates that host's exact OS handle.
%   The numerical child is not killed: its existing OS monitor must request
%   cooperative stop, recover the exact partial MAT, exit, and remove its IPC.
%   All bootstrap, PID, source and recovered-result evidence is retained in
%   one new directory. No user's existing MATLAB process is inspected/killed.
arguments
    options.OutputDirectory (1,1) string = ""
    options.StartupTimeout (1,1) double {mustBePositive,mustBeFinite} = 180
    options.ExitTimeout (1,1) double {mustBePositive,mustBeFinite} = 120
end
assert(ispc,'mdemat:build:WindowsParentExitVerifier', ...
    'This verifier exercises the native Windows MATLAB OS monitor.');
root=string(fileparts(fileparts(mfilename('fullpath'))));
beforePath=path;pathGuard=onCleanup(@()path(beforePath));
addpath(root);setupMdeMat();
[~,reviewed]=mdemat.application.experiment.refreshExampleCatalog(force=true);
source=reviewed.Snapshot.Production;
token=string(java.util.UUID.randomUUID().toString());
directory=options.OutputDirectory;
if strlength(directory)==0
    directory=fullfile(root,'outputs','checks','gui-parent-exit',token);
end
assert(~isfolder(directory),'mdemat:build:ExistingParentExitEvidence', ...
    'Choose a new output directory; previous lifecycle evidence is never overwritten.');
mkdir(directory);directory=string(java.io.File(char(directory)).getCanonicalPath());
script=fullfile(directory,'ownedParent.m');readyFile=fullfile(directory,'ready.mat');
startedFile=fullfile(directory,'started.mat');reportFile=fullfile(directory,'report.json');
writeText(script,parentScript(root,directory,token));
executable=fullfile(matlabroot,'bin','win64','MATLAB.exe');
assert(isfile(executable),'mdemat:build:MatlabExecutable','The current native MATLAB executable is unavailable.');
argumentsList=java.util.ArrayList();
for item=[string(executable),"-batch","run('"+literal(script)+"')"]
    argumentsList.add(java.lang.String(char(item)));
end
argumentsList.toArray(javaArray('java.lang.String',argumentsList.size()));
builder=java.lang.ProcessBuilder(argumentsList);builder.directory(java.io.File(char(directory)));
prefs=fullfile(directory,'preferences');mkdir(prefs);
builder.environment().put(java.lang.String('MATLAB_PREFDIR'),java.lang.String(char(prefs)));
builder.redirectOutput(java.io.File(char(fullfile(directory,'parent-native.log'))));
builder.redirectError(java.io.File(char(fullfile(directory,'parent-native-error.log'))));
process=builder.start();
guard=onCleanup(@()releaseOwnedParent(process,startedFile,token));
report=struct('Version','1.0.0','Status','RUNNING','Scope', ...
    'Actual Windows parent-process termination; child numerical kernels are never forcibly stopped.', ...
    'EvidenceDirectory',directory,'ProductionSourceStamp',source.Stamp, ...
    'ExperimentSourceStamp',reviewed.Stamp,'MetadataSHA256',reviewed.Snapshot.MetadataSHA256);
try
    clock=tic;
    while ~isfile(readyFile)&&process.isAlive()&&toc(clock)<options.StartupTimeout,pause(.1);end
    assert(isfile(readyFile),'mdemat:build:ParentExitNotReady', ...
        'The owned parent did not publish an actual accepted frame. Inspect parent-native logs and started.mat.');
    data=load(readyFile,'message');ready=data.message;
    assert(isstruct(ready)&&isscalar(ready)&&mdemat.utils.base.isPlainValue(ready)&& ...
        all(isfield(ready,{'Token','ParentPID','ParentStartTicks','ChildPID','ChildStartTicks', ...
        'SessionDirectory','RecoveryDirectory','ProductionSourceStamp','ExperimentSourceStamp', ...
        'MetadataSHA256','FrameTime','FrameSequence','AcceptedStep'}))&& ...
        string(ready.Token)==token&&string(ready.ProductionSourceStamp)==source.Stamp&& ...
        string(ready.ExperimentSourceStamp)==reviewed.Stamp&& ...
        string(ready.MetadataSHA256)==reviewed.Snapshot.MetadataSHA256&& ...
        ready.FrameSequence>0&&ready.AcceptedStep>0&&ready.FrameTime>0&&ready.FrameTime<1e6, ...
        'mdemat:build:ParentExitIdentity','The ready record does not identify this owned source/process/accepted frame.');
    validateattributes(ready.ParentPID,{'double'},{'scalar','finite','positive','integer'});
    validateattributes(ready.ChildPID,{'double'},{'scalar','finite','positive','integer'});
    assert(ready.ParentPID~=feature('getpid')&&ready.ChildPID~=feature('getpid')&& ...
        ready.ParentPID~=ready.ChildPID&&process.isAlive(), ...
        'mdemat:build:ParentExitOwnership','Only the independently launched parent may be terminated.');
    parent=ownedHandle(ready.ParentPID,ready.ParentStartTicks);
    parentGuard=onCleanup(@()disposeOwnedHandle(parent));
    child=ownedHandle(ready.ChildPID,ready.ChildStartTicks);
    childGuard=onCleanup(@()disposeOwnedHandle(child));
    % The handle/start-time check binds termination to the exact process,
    % rather than trusting a PID which the OS might subsequently reuse.
    clock=tic;parent.Kill();
    while ~parent.HasExited&&toc(clock)<options.ExitTimeout,pause(.1);end
    assert(parent.HasExited,'mdemat:build:ParentExitFailed','The owned host did not exit.');
    recovery=string(ready.RecoveryDirectory);ipc=string(ready.SessionDirectory);
    while toc(clock)<options.ExitTimeout
        files=dir(fullfile(recovery,'*.mat'));
        if child.HasExited&&~isfolder(ipc)&&isscalar(files),break;end
        pause(.1);
    end
    assert(child.HasExited&&~isfolder(ipc), ...
        'mdemat:build:ParentExitChildLeak','The numerical child did not exit and reclaim its owned IPC.');
    childExitSeconds=toc(clock);
    files=dir(fullfile(recovery,'*.mat'));
    assert(isscalar(files),'mdemat:build:ParentExitRecovery','Expected exactly one recovered unconsumed terminal MAT.');
    recovered=fullfile(files(1).folder,files(1).name);
    copyfile(recovered,fullfile(directory,'recovered-terminal.mat'));
    data=load(recovered,'message');terminal=data.message;
    assert(mdemat.utils.base.isPlainValue(terminal)&&string(terminal.State)=="PARTIAL"&& ...
        ~isempty(terminal.PartialResult)&&isempty(fieldnames(terminal.Error)), ...
        'mdemat:build:ParentExitPartial','OS monitoring must preserve a genuine partial result without a numerical error.');
    assert(terminal.Persistent&&~terminal.HasFigures&&~terminal.ParentPIDInspectionAvailable&& ...
        string(terminal.WorkerStopReason)=="OwnerReleased", ...
        'mdemat:build:ParentExitOSMonitor','The reusable child must stop through its OS-monitor abandonment signal.');
    result=mdemat.application.experiment.restorePortableResult(terminal.PartialResult);
    acceptedTime=result.Solution.Time;observation=terminal.ObservationReport;
    report.ReadyIdentity=ready;report.ExperimentSourceIdentity=observation.SourceIdentity;
    assert(acceptedTime>=ready.FrameTime&&acceptedTime<1e6&&acceptedTime==observation.Time&& ...
        acceptedTime==observation.Boundary.Time&&observation.AcceptedSteps>=ready.AcceptedStep, ...
        'mdemat:build:ParentExitTime','Recovered physical time and accepted-boundary observations must agree.');
    assert(observation.SourceIdentity.Consistent&&observation.SourceIdentity.StartStamp==reviewed.Stamp&& ...
        observation.SourceIdentity.EndStamp==reviewed.Stamp, ...
        'mdemat:build:ParentExitSource','The recovered terminal must identify the same unmodified experiment source and metadata.');
    referenceOwner=mdemat.application.experiment.ExperimentRun( ...
        mdemat.application.experiment.validateRequest("heatExample", ...
        struct('resolution',16,'finalTime',acceptedTime,'dt',.001)));
    referenceGuard=onCleanup(@()delete(referenceOwner));
    reference=referenceOwner.run();
    assert(isequal(result.Solution.Values,reference.Solution.Values)&&acceptedTime==reference.Solution.Time, ...
        'mdemat:build:ParentExitValues','The recovered accepted values differ from an independent exact-horizon run.');
    clear referenceGuard
    [~,after]=mdemat.application.experiment.refreshExampleCatalog(reviewed,force=true);
    afterProduction=after.Snapshot.Production;
    assert(afterProduction.Stamp==source.Stamp&&after.Stamp==reviewed.Stamp&& ...
        ~after.Changed&&~after.RequiresNewSession&& ...
        isequal(fileIdentities(source.Files),fileIdentities(afterProduction.Files)), ...
        'mdemat:build:ParentExitSourceChanged','Production bytes or experiment metadata changed during verification.');
    report.Status='PASS';report.ParentPID=ready.ParentPID;report.ChildPID=ready.ChildPID;
    report.ParentActuallyExited=logical(parent.HasExited);report.ChildActuallyExited=logical(child.HasExited);
    report.ParentTermination='Kill on the owned parent OS handle; no process-tree kill.';
    report.IPCRemoved=~isfolder(ipc);report.SessionDirectory=ipc;report.RecoveryDirectory=recovery;
    report.FrameTime=ready.FrameTime;report.AcceptedTime=acceptedTime;
    report.AcceptedSteps=observation.AcceptedSteps;report.ExactReferenceValues=true;
    report.StopReason=terminal.WorkerStopReason;report.ChildExitSeconds=childExitSeconds;
    report.ProductionSourceIdentity=struct('StartStamp',source.Stamp,'EndStamp',afterProduction.Stamp, ...
        'Consistent',true,'Scope','Complete production Path/Bytes/SHA256 records, excluding experiment metadata.');
    report.SourceFiles=source.Files;
    writeBuildEvidence(reportFile,report);
    rmdir(recovery,'s');
    clear childGuard parentGuard guard
catch failure
    report.Status='FAILED';report.Error=struct('Identifier',failure.identifier, ...
        'Message',failure.message,'Report',getReport(failure,'extended','hyperlinks','off'));
    clear referenceGuard childGuard parentGuard guard
    try
        writeBuildEvidence(reportFile,report);
    catch evidenceFailure
        failure=addCause(failure,evidenceFailure);
    end
    rethrow(failure);
end
end

function releaseOwnedParent(process,startedFile,token)
% Value-bound cleanup never captures the verifier's mutable workspace.
if isfile(startedFile)
    try
        data=load(startedFile,'message');started=data.message;
        if string(started.Token)==token&&isfolder(started.SessionDirectory)
            writeText(fullfile(started.SessionDirectory,'abandon.request'),"VerifierReleased");
        end
    catch
        % Preserve the original verification failure and its artifacts.
    end
end
if process.isAlive()
    % This Java process was created by this invocation, never user-supplied.
    try
        process.destroyForcibly();
    catch
    end
end
end

function disposeOwnedHandle(handle)
try
    handle.Dispose();
catch
end
end

function process=ownedHandle(pid,startTicks)
process=System.Diagnostics.Process.GetProcessById(int32(pid));
assert(strcmpi(char(process.ProcessName),'MATLAB')&&int64(process.StartTime.Ticks)==startTicks&&~process.HasExited, ...
    'mdemat:build:ParentExitProcessIdentity','The owned MATLAB process identity no longer matches its ready record.');
nativeHandle=process.Handle;
assert(nativeHandle.ToInt64()~=0,'mdemat:build:ParentExitProcessHandle','Cannot bind the exact owned OS process handle.');
end

function text=parentScript(root,directory,token)
text=join(["addpath('"+literal(root)+"');setupMdeMat;"; ...
    "session=mdemat.application.experiment.WorkerSession(workerThreads=1);"; ...
    "guard=onCleanup(@()session.close());"; ...
    "request=mdemat.application.experiment.validateRequest('heatExample',struct('resolution',16,'finalTime',1e6,'dt',.001));"; ...
    "owner=mdemat.application.experiment.ExperimentRun(request);"; ...
    "owner.queue(isolated=true,session=session,autoPoll=false,liveVisualization=true,visualizationInterval=.1);"; ...
    "message=struct('Token','"+token+"','ParentPID',feature('getpid'),'SessionDirectory',session.Directory,'RecoveryDirectory',session.RecoveryDirectory);"; ...
    "save('"+literal(fullfile(directory,'started.mat'))+"','message','-v7');"; ...
    "published=false;"; ...
    "while ismember(owner.State,[""RUNNING"",""QUEUED""])"; ...
    "pause(.05);owner.pollWorker();"; ...
    "if ~published&&owner.FrameSequence>0&&isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>0"; ...
    "[~,reviewed]=mdemat.application.experiment.refreshExampleCatalog(force=true);source=reviewed.Snapshot.Production;"; ...
    "parent=System.Diagnostics.Process.GetCurrentProcess();child=System.Diagnostics.Process.GetProcessById(int32(owner.WorkerInfo.PID));"; ...
    "message=struct('Token','"+token+"','ParentPID',feature('getpid'),'ParentStartTicks',int64(parent.StartTime.Ticks),'ChildPID',owner.WorkerInfo.PID,'ChildStartTicks',int64(child.StartTime.Ticks),'SessionDirectory',session.Directory,'RecoveryDirectory',session.RecoveryDirectory,'ProductionSourceStamp',source.Stamp,'ExperimentSourceStamp',reviewed.Stamp,'MetadataSHA256',reviewed.Snapshot.MetadataSHA256,'FrameTime',owner.LatestFrame.Data.Time,'FrameSequence',owner.FrameSequence,'AcceptedStep',owner.Progress.AcceptedStep);"; ...
    "parent.Dispose();child.Dispose();"; ...
    "temporary='"+literal(fullfile(directory,'ready-writing.mat'))+"';save(temporary,'message','-v7');movefile(temporary,'"+literal(fullfile(directory,'ready.mat'))+"');published=true;"; ...
    "end";"end"; ...
    "error('mdemat:build:ParentExitFinishedEarly','The owned host finished before forced parent-exit verification.');"],newline);
end
function identities=fileIdentities(files)
identities=struct('Path',{files.Path},'Bytes',{files.Bytes},'SHA256',{files.SHA256});
end
function text=literal(value)
text=replace(string(value),"'","''");
end
function writeText(file,text)
stream=fopen(file,'w','n','UTF-8');assert(stream>=0,'mdemat:build:ParentExitEvidence','Cannot write owned verifier evidence.');
guard=onCleanup(@()fclose(stream));fwrite(stream,unicode2native(char(text),'UTF-8'),'uint8');
end
