function report=verifyResponsiveWorkbench(root)
%VERIFYRESPONSIVEWORKBENCH Verify desktop events during an atomic worker region.
%   Run only in an owned temporary checkout. A three-second test-only busy
%   region uses one prewarmed Java native wait before the original Poisson
%   invocation. Pure MATLAB loops can deliver timer callbacks in R2025b and
%   are therefore not an atomicity oracle. Exact source bytes are restored
%   on success and failure. This is a responsiveness acceptance probe, not a
%   performance comparison of PDE solvers.
arguments
    root (1,1) string
end
directory=replace(root,'\','/');temporary=replace(string(tempdir),'\','/');
if ispc,directory=lower(directory);temporary=lower(temporary);end
assert(startsWith(directory,temporary),'mdemat:build:OwnedTemporaryCopy', ...
    'The atomic-region probe may edit only an owned temporary checkout.');
output=fullfile(root,'outputs','checks');if ~isfolder(output),mkdir(output);end
probeDirectory=string(tempname(output));mkdir(probeDirectory);
probeGuard=onCleanup(@()removeProbe(probeDirectory));
file=fullfile(root,'toolbox','examples','elliptic','poissonExample.m');
original=readBytes(file);originalSHA=digest(original);
sourceGuard=onCleanup(@()writeBytes(file,original));
text=native2unicode(reshape(original,1,[]),'UTF-8');
anchor='callerPath=path;examplePath=onCleanup(@()path(callerPath));';
position=strfind(text,anchor);
assert(isscalar(position),'mdemat:build:AtomicProbeAnchor','Expected the unchanged Poisson body anchor.');
injection=atomicRegion(probeDirectory);
writeBytes(file,unicode2native([text(1:position-1),char(injection),text(position:end)],'UTF-8'));
injectedSHA=digest(readBytes(file));
assert(injectedSHA~=originalSHA,'mdemat:build:AtomicProbeInjection','The owned source probe must change its bytes.');
setupMdeMat();maxNumCompThreads(1);
caller=figure('Visible','off','Name','Responsive-workbench caller figure');
callerGuard=onCleanup(@()deleteFigure(caller));
baselineTimers=ownedTimerNames();
app=mdemat.experiments(visible="on");appGuard=onCleanup(@()closeApp(app));
app.chooseFamily("elliptic");app.selectExample("poissonExample");app.enterExperiment();
parameters=struct('method',"fdm",'meshType',"unstructured",'meshSeed',0, ...
    'resolution',[8,6],'plot',false);
app.setParameters(parameters);app.Controls.WorkerThreads.Value=1;
observations=struct('Version','1.0.0','Stage',"CONFIGURED",'OraclesPassed',false, ...
    'OriginalSHA256',originalSHA,'InjectedSHA256',injectedSHA,'Input',parameters);
heartbeats=zeros(20000,1);heartbeatCount=0;activeTag="";cancelInRegion=false;cancelDelivered=false;
heartbeat=timer('Name','MdeMat atomic-region heartbeat','ExecutionMode','fixedSpacing', ...
    'Period',.05,'BusyMode','drop','TimerFcn',@tick);
heartbeatGuard=onCleanup(@()deleteTimer(heartbeat));start(heartbeat);

setTag("synchronous");run=app.runSelected(queued=false,isolated=false);
assert(run.State=="COMPLETED",'mdemat:build:ProbeSynchronous','The original Poisson invocation must complete.');
reference=run.Result.Solution.Values;
synchronous=regionRecord(activeTag,heartbeats(1:heartbeatCount));
observations.SynchronousAtomicRegion=synchronous;saveObservations("SYNCHRONOUS_COMPLETE");
assert(synchronous.HeartbeatsInsideInterior==0,'mdemat:build:ProbeAtomicity', ...
    'The controlled synchronous region unexpectedly yielded desktop events.');

setTag("isolated");run=app.runSelected();waitForTerminal(run,180);
assert(run.WorkerInfo.Isolated&&isfinite(run.WorkerInfo.PID)&&run.WorkerInfo.PID>0&& ...
    run.WorkerInfo.PID~=feature('getpid'), ...
    'mdemat:build:WorkerIsolation','The GUI must use a distinct MATLAB process.');
assert(run.State=="COMPLETED",'mdemat:build:ProbeWorker','The isolated Poisson invocation must complete.');
isolated=regionRecord(activeTag,heartbeats(1:heartbeatCount));
observations.IsolatedAtomicRegion=isolated;observations.Worker=run.WorkerInfo;
observations.AcceptedValuesBitwiseEqual=isequaln(run.Result.Solution.Values,reference);
saveObservations("ISOLATED_COMPLETE");
assert(isolated.HeartbeatsInsideInterior>0,'mdemat:build:DesktopBlocked', ...
    'The desktop delivered no events while the child was in its atomic busy region.');
assert(isequaln(run.Result.Solution.Values,reference), ...
    'mdemat:build:WorkerNumericalMutation','Independent execution changed the original Poisson accepted values.');
worker=run.WorkerInfo;workerReport=run.ObservationReport.Worker;

setTag("cancel");cancelInRegion=true;run=app.runSelected();waitForTerminal(run,180);
assert(cancelDelivered&&run.CancelRequested,'mdemat:build:StopDelivery', ...
    'The real GUI stop callback was not delivered during the child atomic region.');
assert(ismember(run.State,["CANCELLED","PARTIAL"]),'mdemat:build:StopBoundary', ...
    'A cooperative stop must preserve its actual cancellation/accepted-result state.');
cancelled=regionRecord(activeTag,heartbeats(1:heartbeatCount));
observations.CooperativeStopAtomicRegion=cancelled;observations.StopState=run.State;
observations.CancelDelivered=cancelDelivered;observations.CancelWorker=run.WorkerInfo;
saveObservations("COOPERATIVE_STOP_COMPLETE");
assert(cancelled.HeartbeatsInsideInterior>0,'mdemat:build:StopDesktopBlocked', ...
    'The desktop must continue delivering events before the worker reaches its stop boundary.');
if run.State=="PARTIAL"
    assert(~isempty(run.PartialResult),'mdemat:build:MissingAcceptedResult', ...
        'A partial stop must expose the actual accepted result.');
end
cancelState=run.State;cancelReport=run.ObservationReport;cancelWorker=run.WorkerInfo;
stop(heartbeat);delete(heartbeat);clear heartbeatGuard
app.close();drawnow;clear appGuard
assert(isgraphics(caller),'mdemat:build:CallerFigure','Closing the workbench deleted a caller-owned figure.');
writeBytes(file,original);clear sourceGuard
assert(digest(readBytes(file))==originalSHA,'mdemat:build:SourceRestore','Owned source bytes were not restored exactly.');
observations.ExactOriginalBytesRestored=true;
clock=tic;
while (isfolder(worker.Directory)||isfolder(cancelWorker.Directory))&&toc(clock)<30,pause(.05);end
observations.RemainingWorkerDirectories=strings(0,1);
for candidate=[string(worker.Directory),string(cancelWorker.Directory)]
    if isfolder(candidate),observations.RemainingWorkerDirectories(end+1,1)=candidate;end
end
saveObservations("RESOURCE_CHECK_COMPLETE");
assert(~isfolder(worker.Directory)&&~isfolder(cancelWorker.Directory), ...
    'mdemat:build:WorkerCleanup','A finished figure-free worker retained its owned transport directory.');
assert(isequal(sort(ownedTimerNames()),sort(baselineTimers)), ...
    'mdemat:build:TimerCleanup','The workbench retained an owned polling/source/refresh timer.');
report=struct('Version','1.0.0','MATLAB',version,'Release',version('-release'), ...
    'Source',struct('File',"toolbox/examples/elliptic/poissonExample.m", ...
    'OriginalSHA256',originalSHA,'InjectedSHA256',injectedSHA,'ExactOriginalBytesRestored',true), ...
    'Input',parameters,'SynchronousAtomicRegion',synchronous,'IsolatedAtomicRegion',isolated, ...
    'CooperativeStopAtomicRegion',cancelled,'StopState',cancelState,'StopReport',cancelReport, ...
    'Worker',worker,'WorkerReport',workerReport,'ParentPID',feature('getpid'), ...
    'AcceptedValuesBitwiseEqual',true,'CallerFigurePreserved',true, ...
    'OwnedTimersReclaimed',true,'WorkerDirectoriesReclaimed',true,'OraclesPassed',true, ...
    'Scope','One prewarmed three-second Java native wait precedes the unchanged finite Poisson solve in an owned source copy. The half-second call-boundary margins are excluded from the atomic interior; all raw UTC samples remain recorded. This tests desktop event delivery during a native call, not a claim that every MATLAB loop blocks or a hardware/PDE performance threshold.');
writeBuildEvidence(fullfile(output,'responsive-workbench.json'),report);
clear callerGuard probeGuard

    function setTag(tag)
        activeTag=tag;heartbeatCount=0;
        writeBytes(fullfile(probeDirectory,'active-tag.txt'),unicode2native(char(tag),'UTF-8'));
    end
    function saveObservations(stage)
        observations.Stage=stage;
        writeBuildEvidence(fullfile(output,'responsive-workbench-observations.json'),observations);
    end
    function tick(~,~)
        if heartbeatCount<numel(heartbeats)
            heartbeatCount=heartbeatCount+1;heartbeats(heartbeatCount)=utcSeconds();
        end
        if cancelInRegion&&~cancelDelivered&&isfile(fullfile(probeDirectory,activeTag+"-start.mat"))&& ...
                ~isfile(fullfile(probeDirectory,activeTag+"-end.mat"))&&isvalid(app)&& ...
                ~isempty(app.Controller)&&app.Controller.State=="RUNNING"
            try,started=load(fullfile(probeDirectory,activeTag+"-start.mat"),'stamp');
            catch,return;end % The owned start file may still be closing.
            if utcSeconds()<=started.stamp+.5,return;end
            callback=app.Controls.Cancel.ButtonPushedFcn;callback([],[]);cancelDelivered=true;
        end
    end
    function record=regionRecord(tag,samples)
        started=load(fullfile(probeDirectory,tag+"-start.mat"),'stamp');
        finished=load(fullfile(probeDirectory,tag+"-end.mat"),'stamp');
        inside=samples(samples>started.stamp&samples<finished.stamp);
        interior=samples(samples>started.stamp+.5&samples<finished.stamp-.5);
        assert(finished.stamp-started.stamp>1,'mdemat:build:ProbeInterior', ...
            'The controlled native interval has no nonempty interior.');
        record=struct('StartUTCSeconds',started.stamp,'EndUTCSeconds',finished.stamp, ...
            'HeartbeatsInsideRegion',numel(inside),'HeartbeatUTCSeconds',reshape(inside,1,[]), ...
            'CallBoundaryMarginSeconds',.5,'HeartbeatsInsideInterior',numel(interior), ...
            'InteriorHeartbeatUTCSeconds',reshape(interior,1,[]), ...
            'MeasuredRegionSeconds',finished.stamp-started.stamp);
    end
end

function text=atomicRegion(directory)
quoted=replace(replace(directory,'\','/'),"'","''");
text="% Owned acceptance probe: one prewarmed native call, no PDE change."+newline+ ...
    "mdematProbeDirectory='"+quoted+"';"+newline+ ...
    "mdematProbeTag=strtrim(string(fileread(fullfile(mdematProbeDirectory,'active-tag.txt'))));"+newline+ ...
    "java.lang.Thread.sleep(0);"+newline+ ...
    "stamp=posixtime(datetime('now',TimeZone='UTC'));"+newline+ ...
    "save(fullfile(mdematProbeDirectory,mdematProbeTag+'-start.mat'),'stamp');"+newline+ ...
    "java.lang.Thread.sleep(3000);"+newline+ ...
    "stamp=posixtime(datetime('now',TimeZone='UTC'));"+newline+ ...
    "save(fullfile(mdematProbeDirectory,mdematProbeTag+'-end.mat'),'stamp');"+newline;
end
function waitForTerminal(run,timeout)
clock=tic;
while isvalid(run)&&ismember(run.State,["QUEUED","RUNNING"])&&toc(clock)<timeout,pause(.025);end
assert(isvalid(run)&&~ismember(run.State,["QUEUED","RUNNING"]), ...
    'mdemat:build:WorkerTimeout','The finite owned workbench probe did not reach a terminal state.');
if run.State=="FAILED"
    error('mdemat:build:WorkerProbeFailed','%s',run.Error.Report);
end
end
function value=utcSeconds(),value=posixtime(datetime('now',TimeZone='UTC'));end
function names=ownedTimerNames()
timers=timerfindall();names=strings(0,1);
if ~isempty(timers),all=string({timers.Name});names=reshape(all(startsWith(all,"MdeMat ")),[],1);end
end
function closeApp(app)
if ~isvalid(app),return;end
if ~isempty(app.Controller)&&isvalid(app.Controller)&&ismember(app.Controller.State,["RUNNING","QUEUED"])
    app.Controller.cancel();clock=tic;
    while isvalid(app)&&ismember(app.Controller.State,["RUNNING","QUEUED"])&&toc(clock)<30,pause(.05);end
end
if isvalid(app),delete(app);end
end
function deleteTimer(timer)
if isvalid(timer),stop(timer);delete(timer);end
end
function deleteFigure(figure),if isgraphics(figure),delete(figure);end;end
function removeProbe(directory),if isfolder(directory),rmdir(directory,'s');end;end
function bytes=readBytes(file)
stream=fopen(file,'rb');assert(stream>=0);guard=onCleanup(@()fclose(stream));
bytes=fread(stream,Inf,'*uint8');
end
function writeBytes(file,bytes)
stream=fopen(file,'wb');assert(stream>=0);guard=onCleanup(@()fclose(stream));fwrite(stream,bytes,'uint8');
end
function value=digest(bytes)
algorithm=java.security.MessageDigest.getInstance('SHA-256');algorithm.update(uint8(bytes));
value=string(reshape(lower(dec2hex(typecast(algorithm.digest(),'uint8'),2)).',1,[]));
end
