function report=benchmarkGuiWorkerReuse(options)
%BENCHMARKGUIWORKERREUSE Measure cold and reused native jobs on equal inputs.
% All jobs execute the same heat numerical problem with one thread and no
% plots or study writes. Whole-call wall includes source checks, process
% startup where applicable, numerical work, binary IPC and result restore.
% Numerical owner and serialization scopes are reported independently;
% their wall remainder must not be described as isolated IPC overhead.
arguments
    options.repeats (1,1) double {mustBeInteger,mustBePositive} = 3
    options.measurePrewarm (1,1) logical = false
end
request=mdemat.application.experiment.validateRequest("heatExample", ...
    struct('plot',false,'resolution',32,'finalTime',.02,'dt',.001));
parentThreads=maxNumCompThreads();threadGuard=onCleanup(@()maxNumCompThreads(parentThreads)); %#ok<NASGU>
maxNumCompThreads(1);figures=findall(groot,'Type','figure');timers=timerfindall;
referenceOwner=mdemat.application.experiment.ExperimentRun(request);
referenceGuard=onCleanup(@()deleteIfValid(referenceOwner)); %#ok<NASGU>
reference=referenceOwner.run();referenceValues=reference.Solution.Values;
session=mdemat.application.experiment.WorkerSession(workerThreads=1);
sessionGuard=onCleanup(@()closeSession(session));
first=sample(session);warm=repmat(first,1,options.repeats);cold=warm;
for iteration=1:options.repeats
    if mod(iteration,2)==1,order=["cold","warm"];else,order=["warm","cold"];end
    for route=order
        if route=="warm",warm(iteration)=sample(session);
        else,cold(iteration)=sample([]);end
    end
end
assert(all([warm.PID]==first.PID)&&numel(unique([cold.PID]))==options.repeats&& ...
    ~any([cold.PID]==first.PID),'mdemat:benchmark:WorkerPID', ...
    'The warm session must reuse its process; one-shot workers must be distinct.');
directory=session.Directory;session.close();awaitExit(session.Process,directory);clear sessionGuard
prewarm=[];
if options.measurePrewarm
    prepared=mdemat.application.experiment.WorkerSession(workerThreads=1);
    preparedGuard=onCleanup(@()closeSession(prepared));clock=tic;prepared.start();
    while ~prepared.IsReady&&prepared.IsRunning&&toc(clock)<180,pause(.025);prepared.poll();end
    assert(prepared.IsReady,'mdemat:benchmark:WorkerReady','The prewarmed process did not become ready.');
    readySeconds=toc(clock);submission=sample(prepared);
    assert(submission.Worker.ProcessReused&&~submission.Worker.ColdStartup, ...
        'mdemat:benchmark:Prewarm','A submission to the prepared process was reported as a cold start.');
    prewarm=struct('SessionReadySeconds',readySeconds,'FirstSubmission',submission, ...
        'Scope','Readiness is paid before submission; this overlaps parameter editing, not a reduction of total MATLAB initialization work.');
    directory=prepared.Directory;prepared.close();awaitExit(prepared.Process,directory);clear preparedGuard
end
assert(isequal(findall(groot,'Type','figure'),figures)&&isequal(timerfindall,timers), ...
    'mdemat:benchmark:WorkerResources','The native benchmark retained a Figure or timer.');
report=struct('Version','1.0.0','Schema','MdeMat.guiWorkerReuseBenchmark','MATLAB',version, ...
    'Computer',computer,'Threads',1,'Input',request.Parameters,'FirstPersistent',first, ...
    'ColdOneShot',cold,'WarmPersistent',warm,'ColdMedianSeconds',median([cold.WallSeconds]), ...
    'WarmMedianSeconds',median([warm.WallSeconds]), ...
    'ObservedMedianRatio',median([cold.WallSeconds])/median([warm.WallSeconds]), ...
    'Prewarmed',prewarm, ...
    'AcceptedValuesBitwiseEqual',true,'OwnedResourcesReclaimed',true,'OraclesPassed',true, ...
    'Scope','Actual heatExample numerical workload; serial one-thread jobs with plots and numerical writes disabled. Bitwise accepted values, time and accuracy tables agree with the direct numerical oracle; observation metadata and saved references may differ between implementations. First reusable process startup is separate; warm jobs alternate with fresh one-shot workers. Whole-call wall includes exact source verification and result restoration; the remainder is not pure IPC. No numerical-kernel or process-peak-memory speedup claim.');

    function value=sample(shared)
        owner=mdemat.application.experiment.ExperimentRun(request);guard=onCleanup(@()deleteIfValid(owner)); %#ok<NASGU>
        clock=tic;owner.queue(isolated=true,autoPoll=false,session=shared,workerThreads=1);
        initialPhase=string(owner.Progress.Phase);submittedPID=owner.WorkerInfo.PID;
        while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<180
            pause(.025);owner.pollWorker();
        end
        wall=toc(clock);errorText="";
        if isfield(owner.Error,'Report'),errorText=string(owner.Error.Report);end
        assert(owner.State=="COMPLETED",'mdemat:benchmark:WorkerResult','The actual native job did not finish: %s',errorText);
        assert(isequal(owner.Result.Solution.Values,referenceValues)&& ...
            owner.Result.Solution.Time==reference.Solution.Time&& ...
            isequaln(owner.Result.Tables.Accuracy,reference.Tables.Accuracy)&&~owner.WorkerInfo.HasFigures, ...
            'mdemat:benchmark:WorkerNumerics','The benchmark changed actual values, time or accuracy metadata.');
        value=struct('WallSeconds',wall,'PID',owner.WorkerInfo.PID, ...
            'InitialPhase',initialPhase,'SubmittedPID',submittedPID, ...
            'SourceVerification',owner.ObservationReport.SourceIdentity, ...
            'Worker',owner.ObservationReport.Worker,'Memory',owner.ObservationReport.Memory);
        % The one-shot launcher removes its directory only after native exit.
        if isempty(shared),awaitExit([],owner.WorkerInfo.Directory);end
    end
end

function awaitExit(process,directory)
clock=tic;
while (~isempty(process)&&process.isAlive()||isfolder(directory))&&toc(clock)<45,pause(.1);end
assert((isempty(process)||~process.isAlive())&&~isfolder(directory), ...
    'mdemat:benchmark:WorkerCleanup','The owned worker did not release its process and directory.');
end
function closeSession(session)
if isvalid(session),session.close();end
end
function deleteIfValid(owner)
if isvalid(owner),delete(owner);end
end
