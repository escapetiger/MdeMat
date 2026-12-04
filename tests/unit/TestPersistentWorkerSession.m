classdef TestPersistentWorkerSession < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    % Real GUI-owned MATLAB sessions; all numerical values use the actual API.
    properties (TestParameter)
        frameResolution={3,16}
    end
    methods (Test)
        function constructionIsLazyAndClosingIsIdempotent(test)
            before=timerfindall();session=mdemat.application.experiment.WorkerSession(workerThreads=2);
            test.addTeardown(@()delete(session));
            test.verifyFalse(session.IsRunning);test.verifyFalse(session.IsReady);
            test.verifyEqual(session.Directory,"");test.verifyEqual(session.WorkerThreads,2);
            test.verifyEqual(timerfindall(),before,'The transport owner must not install a second GUI timer.');
            session.close();session.close();test.verifyTrue(session.Closed);
        end
        function twoActualJobsReusePIDAndRetainExactValuesAndExternalOutputs(test)
            test.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',16,'finalTime',.004,'dt',.001)));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            original=owner.run();parentThreads=maxNumCompThreads();stream=rng;
            session=mdemat.application.experiment.WorkerSession(workerThreads=1);test.addTeardown(@()closeSession(session));
            pids=zeros(1,2);
            for index=1:2
                parameters=request.Parameters;
                if index==2,parameters.outputDirectory="relative-output";parameters.plot=false;end
                owner.configure(mdemat.application.experiment.validateRequest("heatExample",parameters));
                timers=timerfindall();owner.queue(isolated=true,session=session,autoPoll=false,workerThreads=index);
                if index==2
                    test.verifyTrue(owner.WorkerInfo.ProcessReused);
                    test.verifyFalse(owner.WorkerInfo.ColdStartup);
                    test.verifyEqual(string(owner.Progress.Phase),"WorkerQueued");
                end
                test.verifyEqual(timerfindall(),timers,'The caller services this queue; no private timer is added.');
                await(owner,180);test.assertEqual(owner.State,"COMPLETED",failureText(owner));
                pids(index)=owner.WorkerInfo.PID;
                test.verifyTrue(owner.WorkerInfo.Persistent);test.verifyTrue(owner.WorkerInfo.ResultConsumed);
                test.verifyEqual(owner.WorkerInfo.ThreadLimit,index);test.verifyFalse(owner.WorkerInfo.HasFigures);
                test.verifyEqual(owner.Result.Solution.Values,original.Solution.Values);
                test.verifyEqual(owner.Result.Solution.Time,original.Solution.Time);
                test.verifyEqual(owner.Result.Tables.Accuracy.LInf,original.Tables.Accuracy.LInf);
                test.verifyEqual(owner.ObservationReport.Worker.WorkingDirectory,string(pwd));
                test.verifyEqual(owner.ObservationReport.Worker.ProcessReused,owner.WorkerInfo.ProcessReused);
                test.verifyEqual(owner.ObservationReport.Worker.ColdStartup,owner.WorkerInfo.ColdStartup);
                test.verifyEmpty(owner.ObservationReport.SourceIdentity.ClearedEntrypoints, ...
                    'Unchanged entries must keep their real function cache across reusable jobs.');
                test.verifyFalse(isfolder(owner.WorkerInfo.Directory),'Consumed binary job files must be reclaimed.');
            end
            test.verifyTrue(all(isfinite(pids)&pids>0&pids==fix(pids)));test.verifyEqual(pids(1),pids(2));
            test.verifyEqual(maxNumCompThreads(),parentThreads);test.verifyEqual(rng,stream);
            test.verifyTrue(isfile(fullfile(pwd,'relative-output','heat_manifest.json')));
            directory=session.Directory;session.close();awaitSession(session,30);
            test.verifyFalse(isfolder(directory));
        end
        function acceptedFramesRetainGeometryAndCancellationUsesActualTime(test,frameResolution)
            figures=findall(groot,'Type','figure');
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',frameResolution,'finalTime',100,'dt',.001))));
            test.addTeardown(@()deleteIfValid(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false,liveVisualization=true,visualizationInterval=.1);
            clock=tic;
            while ismember(owner.State,["QUEUED","RUNNING"])&&owner.FrameSequence==0&&toc(clock)<180
                pause(.05);owner.pollWorker();
            end
            test.assertGreaterThan(owner.FrameSequence,0,failureText(owner)+newline+owner.FrameError);
            frame=owner.LatestFrame;
            test.verifyEqual(frame.Schema,'MdeMat.resultFrame');
            test.verifyEqual(string(frame.Kind),"fdm", ...
                'Reduced PDE coefficients must never be presented as a small ODE state.');
            test.verifyTrue(mdemat.utils.base.isPlainValue(frame));
            test.verifyTrue(isfield(frame.Data.Samples,'Axes')||isfield(frame.Data.Samples,'Coordinates'));
            test.verifyNotEmpty(frame.Data.Samples.Values);
            test.verifyGreaterThan(frame.Data.Time,0);
            test.verifyLessThan(frame.Data.Time,100,'A live frame must precede completion of the requested simulation.');
            test.verifyEqual(findall(groot,'Type','figure'),figures,'The numerical worker creates no parent Figure.');
            owner.cancel();await(owner,180);test.assertEqual(owner.State,"PARTIAL",failureText(owner));
            test.verifyGreaterThan(owner.PartialResult.Solution.Time,0);
            test.verifyLessThan(owner.PartialResult.Solution.Time,100);
            test.verifyEqual(owner.PartialResult.Solution.Time,owner.ObservationReport.Time);
            test.verifyEqual(owner.LatestFrame.Data.Time,owner.PartialResult.Solution.Time, ...
                'The final committed physical frame must be imported before its job files are reclaimed.');
            test.verifyEqual(owner.ObservationReport.Visualization.GeometryWrites,1);
            test.verifyGreaterThanOrEqual(owner.ObservationReport.Visualization.ValueWrites,1);
            visualization=owner.ObservationReport.Visualization;
            test.verifyEqual(visualization.TargetSamplingFraction,.25);
            test.verifyEqual(visualization.SamplingAttempts,visualization.ValueWrites+visualization.SamplingFailures);
            test.verifyGreaterThan(visualization.SamplingSeconds,0);
            pacing=visualization.Pacing;
            test.verifyEqual(pacing.Updates,visualization.SamplingAttempts);
            test.verifyEqual(pacing.WarmSamples,visualization.SamplingAttempts-1);
            test.verifyGreaterThan(pacing.ColdSeconds,0);
            test.verifyLessThanOrEqual(pacing.ColdSeconds,visualization.SamplingSeconds);
            if pacing.WarmSamples==0
                expectedQuiet=visualization.MinimumIntervalSeconds;
                test.verifyEqual(pacing.SmoothedSeconds,0,'Cold setup must not initialize the warm cost estimate.');
            else
                expectedQuiet=max([0,visualization.MinimumIntervalSeconds-visualization.LastSamplingSeconds, ...
                    pacing.SmoothedSeconds*(1/visualization.TargetSamplingFraction-1)]);
                test.verifyGreaterThan(pacing.SmoothedSeconds,0);
            end
            test.verifyEqual(visualization.QuietDelaySeconds,expectedQuiet);
            test.verifyTrue(visualization.FinalFrameCaptured);
            test.verifyEqual(owner.LatestFrame.Data.Time,owner.PartialResult.Solution.Time);
            test.verifyFalse(owner.WorkerInfo.HasFigures);test.verifyEmpty(fieldnames(owner.Error));
            test.verifyEmpty(owner.ObservationErrors, ...
                'A temporarily unavailable physical view is valid and must not be reported as a sampling failure.');
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
        function closingWithoutAConsumerRetainsTheActualPartialMAT(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',16,'finalTime',100,'dt',.001))));
            test.addTeardown(@()deleteIfValid(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);
            clock=tic;
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<180
                pause(.05);owner.pollWorker();
                if isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>0,break;end
            end
            test.assertEqual(owner.State,"RUNNING",failureText(owner));
            test.assertGreaterThan(owner.Progress.AcceptedStep,0);
            recovery=session.RecoveryDirectory;test.addTeardown(@()removeDirectory(recovery));
            directory=session.Directory;session.close();awaitSession(session,45);
            test.verifyFalse(isfolder(directory));
            files=dir(fullfile(recovery,'*.mat'));test.assertNumElements(files,1);
            data=load(fullfile(files(1).folder,files(1).name),'message');message=data.message;
            test.verifyEqual(message.State,"PARTIAL");test.verifyNotEmpty(message.PartialResult);
            accepted=mdemat.application.experiment.restorePortableResult(message.PartialResult);
            test.verifyGreaterThan(accepted.Solution.Time,0);test.verifyLessThan(accepted.Solution.Time,100);
            test.verifyEqual(accepted.Solution.Time,message.ObservationReport.Time);
        end
        function savedOmittedDefaultsExecuteInTheSameNumericalProcess(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            file=definition.Source.DefaultFile;original=readBytes(file);
            originalTime=java.io.File(char(file)).lastModified();
            test.addTeardown(@()restoreDefaults(file,original,originalTime));
            defaults=jsondecode(native2unicode(reshape(original,1,[]),'UTF-8'));
            test.assertTrue(isfield(defaults,'resolution'),'The regression must edit the actual source-adjacent default.');
            defaults.resolution=3;first=mdemat.application.experiment.formatOptionsJSON(defaults,prettyPrint=true);
            defaults.resolution=4;second=mdemat.application.experiment.formatOptionsJSON(defaults,prettyPrint=true);
            test.assertEqual(numel(unicode2native(char(first),'UTF-8')),numel(unicode2native(char(second),'UTF-8')));
            writeSource(file,first);mdemat.application.experiment.exampleCatalog(force=true);
            request=mdemat.application.experiment.validateRequest("heatExample",struct('finalTime',.004,'dt',.001));
            test.verifyFalse(isfield(request.Parameters,'resolution'));
            test.verifyEqual(request.EffectiveParameters.resolution,3);
            firstDefaultSHA=request.Configuration.DefaultSHA256;
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            local=owner.run();test.verifySize(local.Solution.Values,[3,1]);
            test.verifyEqual(local.Solution.Time,.004);
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));pid=owner.WorkerInfo.PID;
            test.verifyEqual(owner.Result.Solution.Values,local.Solution.Values);awaitReady(session,30);
            before=dir(file);modified=java.io.File(char(file)).lastModified();writeSource(file,second);
            test.assertTrue(java.io.File(char(file)).setLastModified(modified));
            after=dir(file);test.verifyEqual(after.bytes,before.bytes);test.verifyEqual(after.datenum,before.datenum);
            % Re-review the actual changed data while keeping resolution
            % omitted. The warm worker must consume the new default without
            % clearing an unchanged entry or starting another MATLAB process.
            request=mdemat.application.experiment.validateRequest("heatExample",request.Parameters);
            test.verifyFalse(isfield(request.Parameters,'resolution'));
            test.verifyEqual(request.EffectiveParameters.resolution,4);
            test.verifyNotEqual(request.Configuration.DefaultSHA256,firstDefaultSHA);
            test.verifyEqual(request.Configuration.EntrySHA256,definition.Source.SHA256);
            owner.configure(request);local=owner.run();test.verifySize(local.Solution.Values,[4,1]);
            test.verifyEqual(local.Solution.Time,.004);
            owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyEqual(owner.WorkerInfo.PID,pid);test.verifySize(owner.Result.Solution.Values,[4,1]);
            test.verifyTrue(owner.WorkerInfo.ProcessReused);test.verifyFalse(owner.WorkerInfo.ColdStartup);
            test.verifyEqual(owner.Result.Solution.Values,local.Solution.Values);
            test.verifyEqual(owner.Result.Solution.Time,local.Solution.Time);
            test.verifyEmpty(owner.ObservationReport.SourceIdentity.ClearedEntrypoints, ...
                'Default-data changes must not invalidate unchanged MATLAB entry code.');
            owner.configure(request);owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyEqual(owner.WorkerInfo.PID,pid);test.verifyEqual(owner.Result.Solution.Values,local.Solution.Values);
            test.verifyEmpty(owner.ObservationReport.SourceIdentity.ClearedEntrypoints, ...
                'An unchanged subsequent job must not clear the just-verified ordinary entry again.');
            session.close();awaitSession(session,30);
        end
        function sharedBytesChangedWithPreservedStatsRequireAFreshWorker(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',8,'finalTime',.002,'dt',.001)));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));pid=owner.WorkerInfo.PID;
            awaitReady(session,30);
            file=fullfile(mdemat.utils.environment.toolboxRoot(),'examples','+mdematstudy','styleMethodFigures.m');
            original=fileread(file);test.addTeardown(@()writeSource(file,original));
            test.assertTrue(contains(original,'%STYLEMETHODFIGURES'));
            changed=replace(original,'%STYLEMETHODFIGURES','%styleMethodFigures');
            test.assertEqual(numel(unicode2native(changed,'UTF-8')),numel(unicode2native(original,'UTF-8')));
            modified=java.io.File(char(file)).lastModified();writeSource(file,changed);
            test.assertTrue(java.io.File(char(file)).setLastModified(modified));
            owner.configure(request);owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"FAILED");test.verifyEqual(owner.WorkerInfo.PID,pid);
            test.verifyEqual(string(owner.Error.Identifier),"mdemat:experiment:NewSessionRequired");
            test.verifyEmpty(owner.Result,'A changed shared helper cannot be silently executed in the old process.');
            session.close();awaitSession(session,30);
        end
        function aLateStartupAbortCannotKillAnAlreadyStartedSession(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',8,'finalTime',.002,'dt',.001)));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));awaitReady(session,30);pid=session.PID;
            % Publish the exact OS-launcher signal after the genuine
            % controlled-startup marker. It must not kill a warm job.
            test.assertTrue(isfile(fullfile(session.Directory,'session-state.mat')));
            file=fullfile(session.Directory,'abort-startup.request');
            stream=fopen(file,'w');test.assertGreaterThanOrEqual(stream,0);fclose(stream);
            owner.configure(request);owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.verifyEqual(owner.WorkerInfo.PID,pid);test.verifyFalse(owner.WorkerInfo.ColdStartup);
            test.verifyTrue(owner.WorkerInfo.ProcessReused);test.verifyTrue(session.IsRunning);
            session.close();awaitSession(session,30);
        end
        function anUnusedColdSessionCanCloseWithoutLeavingItsProcess(test)
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            session.start();directory=session.Directory;session.close();awaitSession(session,45);
            test.verifyFalse(session.IsRunning);test.verifyFalse(isfolder(directory));
        end
        function restartingAnExitedSessionRecoversItsActualUnconsumedTerminal(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('resolution',8,'finalTime',.002,'dt',.001)));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            expected=owner.run();expectedValues=expected.Solution.Values;expectedTime=expected.Solution.Time;
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);clock=tic;
            % Leave the actual terminal unimported; only inspect the session
            % readiness record, never the per-run owner's polling method.
            terminals=[];
            while session.IsRunning&&toc(clock)<180
                pause(.05);session.poll();
                terminals=dir(fullfile(session.Directory,'jobs','*','terminal.mat'));
                if session.State=="IDLE"&&numel(terminals)==1,break;end
            end
            test.assertEqual(session.State,"IDLE");pid=session.PID;oldDirectory=session.Directory;
            recovery=session.RecoveryDirectory;test.addTeardown(@()removeDirectory(recovery));
            test.assertNumElements(terminals,1);test.verifyFalse(session.IsReady,'An unconsumed job still owns the active slot.');
            delete(owner); % Explicit abandonment frees the run lease, not its real terminal.
            if ispc,command=sprintf('taskkill /PID %d /F',pid);
            else,command=sprintf('kill -KILL %d',pid);end
            [status,message]=system(command);test.assertEqual(status,0,message);
            clock=tic;while session.IsRunning&&toc(clock)<30,pause(.1);session.poll();end
            test.assertFalse(session.IsRunning);session.start();
            test.verifyNotEqual(session.Directory,oldDirectory);test.verifyFalse(isfolder(oldDirectory));
            files=dir(fullfile(recovery,'*.mat'));test.assertNumElements(files,1);
            data=load(fullfile(files(1).folder,files(1).name),'message');
            test.verifyEqual(string(data.message.State),"COMPLETED");
            restored=mdemat.application.experiment.restorePortableResult(data.message.Result);
            test.verifyEqual(restored.Solution.Values,expectedValues);test.verifyEqual(restored.Solution.Time,expectedTime);
            replacement=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(replacement));
            replacement.queue(isolated=true,session=session,autoPoll=false);await(replacement,180);
            test.assertEqual(replacement.State,"COMPLETED",failureText(replacement));
            test.verifyNotEqual(replacement.WorkerInfo.PID,pid);
            test.verifyEqual(replacement.Result.Solution.Values,expectedValues);
            session.close();awaitSession(session,30);
        end
        function crashedOwnedProcessCanBeReclaimedAndANewSessionRuns(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct('finalTime',.002)));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner.queue(isolated=true,session=session,autoPoll=false);await(owner,180);
            test.assertEqual(owner.State,"COMPLETED",failureText(owner));awaitReady(session,30);
            pid=session.PID;test.assertEqual(pid,owner.WorkerInfo.PID);test.assertGreaterThan(pid,0);
            directory=session.Directory;
            if ispc,command=sprintf('taskkill /PID %d /F',pid);
            else,command=sprintf('kill -KILL %d',pid);end
            [status,message]=system(command);test.assertEqual(status,0,message);
            clock=tic;while session.IsRunning&&toc(clock)<30,pause(.1);session.poll();end
            test.assertFalse(session.IsRunning);session.poll();test.verifyEqual(session.State,"FAILED");
            session.close();test.verifyFalse(isfolder(directory));
            replacement=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(replacement));
            owner.queue(isolated=true,session=replacement,autoPoll=false);await(owner,180);
            test.verifyEqual(owner.State,"COMPLETED",failureText(owner));test.verifyNotEqual(owner.WorkerInfo.PID,pid);
            replacement.close();awaitSession(replacement,30);
        end
    end
end
function await(owner,seconds)
clock=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<seconds,pause(.05);owner.pollWorker();end
assert(~ismember(owner.State,["QUEUED","RUNNING"]),'mdemat:test:WorkerTimeout','The numerical job did not finish.');
end
function awaitSession(session,seconds)
clock=tic;
while session.IsRunning&&toc(clock)<seconds,pause(.1);session.poll();end
assert(~session.IsRunning,'mdemat:test:WorkerSessionTimeout','The owned numerical session did not exit.');
clock=tic;while isfolder(session.Directory)&&toc(clock)<10,pause(.1);end
end
function awaitReady(session,seconds)
clock=tic;
while ~session.IsReady&&session.IsRunning&&toc(clock)<seconds,pause(.05);session.poll();end
assert(session.IsReady,'mdemat:test:WorkerSessionTimeout','The numerical session did not reach its reusable idle boundary.');
end
function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end
function closeSession(session)
if isvalid(session),session.close();end
end
function deleteIfValid(owner)
if isvalid(owner),delete(owner);end
end
function removeDirectory(directory)
if isfolder(directory),rmdir(directory,'s');end
end
function bytes=readBytes(file)
stream=fopen(file,'rb');assert(stream>=0);guard=onCleanup(@()fclose(stream));
bytes=fread(stream,Inf,'*uint8');
end
function restoreDefaults(file,bytes,modified)
stream=fopen(file,'wb');assert(stream>=0);guard=onCleanup(@()fclose(stream));
assert(fwrite(stream,bytes,'uint8')==numel(bytes));clear guard
assert(java.io.File(char(file)).setLastModified(modified));
mdemat.application.experiment.exampleCatalog(force=true);
end
function writeSource(file,text)
stream=fopen(file,'wb');assert(stream>=0);guard=onCleanup(@()fclose(stream));
bytes=unicode2native(char(text),'UTF-8');assert(fwrite(stream,bytes,'uint8')==numel(bytes));
end
