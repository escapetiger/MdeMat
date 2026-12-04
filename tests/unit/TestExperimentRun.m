classdef TestExperimentRun < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    properties (TestParameter)
        Entry=struct('ode',"protheroRobinsonExample",'elliptic',"anisotropicEllipticExample", ...
            'hyperbolic',"burgersExample",'parabolic',"heatExample", ...
            'radiation',"beamRadiationExample",'plasma',"plasmaCollisionExample")
    end
    methods (Test)
        function trackerNoticeCannotConsumeTheFirstAcceptedValueBoundary(test)
            % Exercise the real process order: the monitor reports a step
            % which the method has committed, then RunControl records its
            % opaque accepted value. No wall-clock speed/pause is an oracle.
            request=mdemat.application.experiment.validateRequest("burgersExample", ...
                struct('plot',false,'resolution',4,'degree',1, ...
                'finalTime',.004,'dt',.001,'cfl',[], ...
                'runtime',struct('Level',0,'UpdateInterval',0,'MemoryEnabled',false)));
            owner=mdemat.application.experiment.ExperimentRun(request);
            test.addTeardown(@()delete(owner));
            monitorSubscription=[];attached=false;genericBeforeBoundary=false;boundarySeen=false;
            listener=addlistener(owner,'Changed',@acceptBoundary);
            test.addTeardown(@()delete(listener));
            test.addTeardown(@releaseMonitor);
            value=owner.run();
            % Explicitly release a monitor listener held by this nested
            % workspace, including when a later test assertion fails.
            releaseMonitor();
            test.verifyTrue(attached);test.verifyTrue(genericBeforeBoundary);
            test.verifyTrue(boundarySeen);test.verifyEqual(owner.State,"PARTIAL");
            test.verifyEmpty(owner.Result);test.verifyNotEmpty(value);
            test.verifyEqual(value,owner.PartialResult);
            test.verifyEqual(owner.ObservationReport.AcceptedSteps,1);
            test.verifyGreaterThan(owner.ObservationReport.Time,0);
            test.verifyLessThan(owner.ObservationReport.Time,.004);
            test.verifyEmpty(fieldnames(owner.Error));test.verifyEmpty(owner.ObservationErrors);
            function acceptBoundary(~,~)
                if owner.State~="RUNNING",return;end
                if ~attached
                    attached=true;
                    % The owner's real monitor listener is already bound;
                    % this later subscriber observes its completed notice.
                    monitorSubscription=mdemat.utils.analyze.observeProgress(@recordTrackerOrder);
                end
                if isfield(owner.Progress,'Boundary')&& ...
                        strcmp(owner.Progress.Boundary.Kind,'accepted')&&owner.Progress.AcceptedStep>0
                    boundarySeen=true;owner.cancel();
                end
            end
            function recordTrackerOrder(value)
                if value.AcceptedStep>0
                    control=mdemat.common.execution.currentControl();
                    if ~isempty(control)&&control.AcceptedSteps==0
                        genericBeforeBoundary=true;
                    end
                end
            end
            function releaseMonitor()
                if ~isempty(monitorSubscription),monitorSubscription=[];end
            end
        end
        function guiNotificationsAreBoundedWhileAcceptedNumericsRemainIdentical(test)
            definition=mdemat.application.experiment.exampleDefinition("heatExample");
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(definition.AbsolutePath)));
            parameters=struct('resolution',48,'finalTime',.128,'dt',.001);
            test.assertEmpty(mdemat.common.execution.currentControl());
            callArguments=namedargs2cell(parameters);started=tic;
            baseline=heatExample(callArguments{:});baselineSeconds=toc(started);
            app=mdemat.experiments(visible="off");test.addTeardown(@()releaseApp(app));
            app.selectExample("heatExample");app.setParameters(parameters);
            owner=app.runSelected(isolated=false);owner.cancel();test.addTeardown(@()delete(owner));
            notifications=0;listener=addlistener(owner,'Changed',@countNotification);
            test.addTeardown(@()delete(listener));
            runningBefore=nnz(startsWith(owner.Log,"Running: "));
            started=tic;actual=owner.run();guiSeconds=toc(started);
            test.verifyEqual(nnz(startsWith(owner.Log,"Running: "))-runningBefore,1);
            test.verifyEqual(owner.State,"COMPLETED");
            test.verifyEqual(owner.ObservationReport.AcceptedSteps,128);
            test.verifyEqual(owner.ObservationReport.AcceptedSteps,baseline.Report.Execution.AcceptedSteps);
            test.verifyEqual(actual.Solution.Values,baseline.Solution.Values);
            test.verifyEqual(actual.Solution.Time,baseline.Solution.Time);
            test.verifyEqual(owner.ObservationReport.Time,baseline.Solution.Time);
            test.verifyTrue(isfield(owner.Progress,'Memory'));
            test.verifyEqual(owner.Progress.Memory.Bytes,owner.ObservationReport.Memory.EndBytes);
            test.verifyEqual(owner.Progress.Memory.SampleCount,owner.ObservationReport.Memory.SampleCount);
            test.verifyGreaterThan(notifications,0);
            test.verifyLessThanOrEqual(notifications,7+ceil(guiSeconds/.125));
            measurement=struct('Version','1.0.0','Workload','128-step periodic heat, 48 physical nodes', ...
                'BaselineSeconds',baselineSeconds,'ActiveHiddenGUISeconds',guiSeconds, ...
                'ControllerSeconds',owner.ElapsedSeconds,'AcceptedSteps',owner.ObservationReport.AcceptedSteps, ...
                'AcceptedTime',owner.ObservationReport.Time,'ChangedNotifications',notifications, ...
                'NotificationIntervalSeconds',.125,'IdenticalAcceptedValues',true, ...
                'Scope','Single measured runs; no speedup claim. Baseline has no control or UI; candidate includes the real hidden workbench listener.');
            fprintf('[MdeMat GUI notification measurement] %s\n',jsonencode(measurement));
            function countNotification(~,~),notifications=notifications+1;end
        end
        function everyRetainedApplicationFamilyStopsWithItsOwnAcceptedData(test,Entry)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest(Entry,exampleTestOptions(Entry,struct())));
            test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@stopAccepted);
            test.addTeardown(@()delete(listener));
            owner.run();
            test.verifyEqual(owner.State,"PARTIAL");test.verifyEmpty(owner.Result);
            test.verifyNotEmpty(owner.PartialResult);test.verifyEmpty(owner.LastSuccessfulResult);
            test.verifyEmpty(fieldnames(owner.Error));test.verifyEqual(owner.ObservationReport.Status,'PARTIAL');
            test.verifyEqual(owner.PartialResult.Report.ObservationReport,owner.ObservationReport);
            test.verifyTrue(mdemat.utils.base.isPlainValue(owner.ObservationReport));
            function stopAccepted(~,~)
                value=owner.Progress;
                accepted=isfield(value,'AcceptedStep')&&value.AcceptedStep>0;
                solved=isfield(value,'Boundary')&&isfield(value.Boundary,'Kind')&&strcmp(value.Boundary.Kind,'solved');
                if owner.State=="RUNNING"&&(accepted||solved),owner.cancel();end
            end
        end
        function successfulRealExampleRestoresEnvironment(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct()));
            owner=mdemat.application.experiment.ExperimentRun(request);
            cleanup=onCleanup(@()delete(owner)); %#ok<NASGU>
            oldPath=path;oldDirectory=pwd;
            result=owner.run();
            test.verifyEqual(owner.State,"COMPLETED");
            test.verifyEqual(result.MeshType,"structured");
            test.verifyTrue(all(isfinite(result.Solution.Values),'all'));
            test.verifyEqual(owner.Result,result);test.verifyEqual(owner.LastSuccessfulResult,result);
            test.verifyEmpty(fieldnames(owner.Error));test.verifyGreaterThanOrEqual(owner.ElapsedSeconds,0);
            test.verifyEqual(path,oldPath);test.verifyEqual(pwd,oldDirectory);
            savedProgress=owner.Progress;
            monitor=mdemat.utils.analyze.ProgressMonitor(struct('Level',0));
            monitor.phase("Work",true);
            test.verifyEqual(owner.Progress,savedProgress,'A completed owner must unsubscribe from progress.');
        end
        function algorithmFailureRetainsOriginalStackAndLastSuccessfulResult(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct())));
            cleanup=onCleanup(@()delete(owner)); %#ok<NASGU>
            success=owner.run();
            owner.configure(mdemat.application.experiment.validateRequest("heatStudy", ...
                struct('dimension',3,'resolution',2,'levels',1,'degree',1, ...
                'finalTime',.001,'dt',.001,'diffusion',eye(2),'verbose',0)));
            oldPath=path;oldDirectory=pwd;
            test.verifyError(@()owner.run(),'mdemat:example:Diffusion');
            test.verifyEqual(owner.State,"FAILED");test.verifyEmpty(owner.Result);
            test.verifyEqual(owner.LastSuccessfulResult,success);
            test.verifyEqual(owner.Error.Identifier,'mdemat:example:Diffusion');
            test.verifyNotEmpty(owner.Error.Stack);test.verifyNotEmpty(owner.Error.Report);
            test.verifyEqual(path,oldPath);test.verifyEqual(pwd,oldDirectory);
            % Exercise the actual GUI timer path too: its callback records
            % the original failure without leaking an uncaught timer error.
            owner.queue();started=tic;
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(started)<30,pause(.025);end
            test.verifyEqual(owner.State,"FAILED");
            test.verifyEqual(owner.Error.Identifier,'mdemat:example:Diffusion');
            test.verifyEqual(owner.LastSuccessfulResult,success);
            test.verifyEqual(path,oldPath);test.verifyEqual(pwd,oldDirectory);
            savedProgress=owner.Progress;
            monitor=mdemat.utils.analyze.ProgressMonitor(struct('Level',0));
            monitor.phase("Work",true);
            test.verifyEqual(owner.Progress,savedProgress,'A failed owner must unsubscribe from progress.');
        end
        function queuedCancellationDoesNotInvokeTheAlgorithmOrLeakTimer(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct())));
            cleanup=onCleanup(@()delete(owner)); %#ok<NASGU>
            before=timerfindall('Name','MdeMat experiment');
            listener=addlistener(owner,'Changed',@cancelQueued);
            guard=onCleanup(@()delete(listener)); %#ok<NASGU>
            owner.queue();
            test.verifyEqual(owner.State,"CANCELLED");test.verifyEmpty(owner.Result);
            test.verifyEqual(owner.ElapsedSeconds,0);
            test.verifyEqual(timerfindall('Name','MdeMat experiment'),before);
            function cancelQueued(~,~)
                if owner.State=="QUEUED",owner.cancel();end
            end
        end
        function acceptedProgressStopsBeforeTheRequestedHorizonAndRetainsThisResult(test)
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("diffusionStudy",exampleTestOptions("diffusionStudy",struct())));
            cleanup=onCleanup(@()delete(owner)); %#ok<NASGU>
            observed=false;
            listener=addlistener(owner,'Changed',@cancelFromProgress);
            guard=onCleanup(@()delete(listener)); %#ok<NASGU>
            oldPath=path;
            result=owner.run();
            test.verifyTrue(observed);test.verifyEqual(owner.State,"PARTIAL");
            test.verifyNotEmpty(result);test.verifyEmpty(owner.Result);test.verifyNotEmpty(owner.PartialResult);
            test.verifyEqual(result,owner.PartialResult);test.verifyEqual(owner.resultForDisplay(),result);
            test.verifyEqual(owner.ObservationReport.AcceptedSteps,1);
            test.verifyLessThan(owner.ObservationReport.Time,.002);
            test.verifyGreaterThan(owner.ObservationReport.Time,0);
            test.verifyEqual(owner.ObservationReport.CompletedCases,0);
            test.verifyEqual(height(result.Tables.Accuracy),0);
            test.verifyGreaterThanOrEqual(owner.ObservationReport.Memory.SampleCount,2);
            test.verifyEmpty(fieldnames(owner.Error));
            test.verifyNotEmpty(fieldnames(owner.Progress));test.verifyEqual(path,oldPath);
            % Once the scope is released a later run may publish normally.
            clear guard
            owner.configure(mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct())));
            value=owner.run();test.verifyEqual(owner.State,"COMPLETED");test.verifyNotEmpty(value);
            function cancelFromProgress(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'AcceptedStep')&& ...
                        owner.Progress.AcceptedStep>0&&~observed
                    observed=true;owner.cancel();
                end
            end
        end
        function nestedOwnersCannotCrossTheirExecutionScopes(test)
            request=mdemat.application.experiment.validateRequest("heatExample",exampleTestOptions("heatExample",struct()));
            first=mdemat.application.experiment.ExperimentRun(request);
            second=mdemat.application.experiment.ExperimentRun(request);
            cleanup=onCleanup(@()delete([first,second])); %#ok<NASGU>
            invoked=false;
            listener=addlistener(first,'Changed',@attemptNested);
            guard=onCleanup(@()delete(listener)); %#ok<NASGU>
            first.run();
            test.verifyTrue(invoked);test.verifyEqual(first.State,"COMPLETED");
            test.verifyEqual(second.State,"FAILED");
            test.verifyEqual(second.Error.Identifier,'mdemat:experiment:ProcessBusy');
            second.run();test.verifyEqual(second.State,"COMPLETED");
            function attemptNested(~,~)
                if first.State=="RUNNING"&&~invoked
                    invoked=true;second.run(throwOnFailure=false);
                end
            end
        end
    end
end
function releaseApp(app)
if isvalid(app),delete(app);end
end
