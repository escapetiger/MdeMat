classdef TestPlotTimesObservation < matlab.unittest.TestCase
    % One public observation plan; sampled interpolation is explicitly owned.
    methods (TestClassSetup)
        function examples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','hyperbolic')));
        end
    end
    methods (Test)
        function preparedBorrowIsScopedAndNeverCountsAsAcceptedWork(test)
            seen=[];control=mdemat.common.execution.RunControl(@observe);
            event=struct('Kind','prepared','Time',0);
            control.boundary(event,struct('U',7,'Time',0));
            test.verifyEqual(seen.Value.U,7);test.verifyEqual(seen.Event,event);
            test.verifyEmpty(fieldnames(control.samplePreparedValue()));
            test.verifyFalse(control.HasAcceptedResult);test.verifyEqual(control.AcceptedSteps,0);
            test.verifyEmpty(fieldnames(control.Snapshot));test.verifyEmpty(control.Time);
            test.verifyNumElements(control.ObservationErrors,1);
            function observe(~)
                seen=control.samplePreparedValue();
                error('mdemat:test:PreparedObserver','Exercise finally cleanup.');
            end
        end
        function publicNodesDriveOrdinaryRunAndInternalConflictsAreRejected(test)
            owner=heatOwner([.005,.015,.03]);test.addTeardown(@()delete(owner));
            test.verifyError(@()owner.run(visualizationMode="realtime"),'mdemat:experiment:ObservationConflict');
            test.verifyError(@()owner.queue(visualizationMode="timeNodes",visualizationTimes=.006), ...
                'mdemat:experiment:ObservationConflict');
            test.verifyEqual(owner.State,"IDLE");result=owner.run();
            test.verifyEqual(owner.FrameCaptureReport.RequestedTimes,[.005,.015,.03]);
            test.verifyEqual([owner.FrameCaptureReport.Records.AcceptedTime],[.01,.02],'AbsTol',3e-15);
            test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],[.005,.015],'AbsTol',3e-15);
            test.verifyTrue(all([owner.FrameCaptureReport.Records.Interpolation]));
            test.verifyEqual(owner.FrameCaptureReport.UnreachedTimes,.03);
            test.verifyEqual(result.Solution.Time,.02,'AbsTol',3e-15);
        end
        function anUndeclaredOdeDenseOutputKeepsHonestAcceptedEndpoints(test)
            parameters=struct('methods',"Sdirk2",'finalTime',.02,'implicitStep',.01, ...
                'plot',false,'plotTimes',[.005,.015]);
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("protheroRobinsonExample",parameters));
            test.addTeardown(@()delete(owner));owner.run();
            test.assertEqual(owner.State,"COMPLETED");
            test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],[.01,.02],'AbsTol',3e-15);
            test.verifyFalse(any([owner.FrameCaptureReport.Records.Interpolation]));
        end
        function cliPhysicalSamplesUseTheSameLinearContractAndResampleReferences(test)
            before=findall(groot,'Type','figure');visibility=get(groot,'DefaultFigureVisible');
            test.addTeardown(@()set(groot,'DefaultFigureVisible',visibility));
            test.addTeardown(@()deleteCreated(before));set(groot,'DefaultFigureVisible','off');
            sample=@(value)mdemat.data.sample.fieldSamples(value.U,coordinates=[0,1],connectivity=[1,2]);
            live=mdematstudy.LiveField(true,sample,"observationTest",1,.02, ...
                plotTimes=[.005,.015],reference=@(X,t)1+X(1,:)+t^2);
            test.addTeardown(@()live.close());
            for pass=1:2
                live.update(struct('Kind','prepared'),struct('Time',0,'U',[1,2]));
                live.update(struct('Kind','accepted'),struct('Time',.01,'U',[1,2]+.01^2));
                figures=setdiff(findall(groot,'Type','figure'),before);
                numeric=findall(figures,'Tag','MdeMatNumeric');reference=findall(figures,'Tag','MdeMatReference');
                test.assertNumElements(numeric,1);test.assertNumElements(reference,1);
                test.verifyEqual(numeric.YData(:),[1;2]+.5*.01^2,'AbsTol',3e-15);
                verifyReferenceSegment(test,reference,[1;2]+.005^2);
                live.update(struct('Kind','accepted'),struct('Time',.02,'U',[1,2]+.02^2));
                test.verifyEqual(numeric.YData(:),[1;2]+.5*(.01^2+.02^2),'AbsTol',3e-15);
                verifyReferenceSegment(test,reference,[1;2]+.015^2);
            end
        end
        function molSamplesInterpolateOnlyBetweenGenuineEndpointsWithExactReference(test)
            aligned=transportOwner([0,.01,.02]);owner=transportOwner([0,.005,.015,.02]);
            test.addTeardown(@()delete(aligned));test.addTeardown(@()delete(owner));
            baseline=aligned.run();result=owner.run();
            test.assertEqual(owner.State,"COMPLETED");test.assertNumElements(owner.CapturedFrames,4);
            test.assertNumElements(aligned.CapturedFrames,3);
            test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],[0,.005,.015,.02],'AbsTol',3e-15);
            test.verifyEqual([owner.FrameCaptureReport.Records.AcceptedTime],[0,.01,.02,.02],'AbsTol',3e-15);
            test.verifyEqual([owner.FrameCaptureReport.Records.Interpolation],[false,true,true,false]);
            test.verifyEqual(owner.CapturedFrames{2}.Data.Samples.Values, ...
                .5*(aligned.CapturedFrames{1}.Data.Samples.Values+aligned.CapturedFrames{2}.Data.Samples.Values),'AbsTol',3e-13);
            test.verifyEqual(owner.CapturedFrames{3}.Data.Samples.Values, ...
                .5*(aligned.CapturedFrames{2}.Data.Samples.Values+aligned.CapturedFrames{3}.Data.Samples.Values),'AbsTol',3e-13);
            for index=[2,3]
                frame=owner.CapturedFrames{index};time=frame.Data.Time;
                test.verifyEqual(frame.Capture.Fraction,.5,'AbsTol',3e-15);
                test.verifyEqual(diff(frame.Capture.SourceTimes),.01,'AbsTol',3e-15);
                test.assertNumElements(frame.Data.References,1);
                reference=frame.Data.References;
                test.verifyEqual(reference.Time,time);
                X=reference.Samples.Coordinates;
                test.verifyEqual(reference.Samples.Values,sin(pi*(X(1,:)-time)),'AbsTol',3e-13);
            end
            test.verifyEqual(result.State.Dofs,baseline.State.Dofs);
            test.verifyEqual(owner.ObservationReport.AcceptedSteps,aligned.ObservationReport.AcceptedSteps);
            test.verifyEmpty(owner.ObservationErrors);test.verifyEmpty(owner.ObservationReport.ObservationErrors);
            report=mdemat.application.experiment.scientificReport(result);
            test.verifyEqual(report.DisplayCapture.Records,owner.FrameCaptureReport.Records);
            restored=mdemat.application.experiment.restorePortableResult(mdemat.application.experiment.portableResult(result));
            test.verifyEqual(restored.Details.DisplayFrames,owner.CapturedFrames);
        end
        function eachRefinementOwnsItsInitialAndInterpolatedSamples(test)
            owner=transportOwner([0,.005,.02],2);test.addTeardown(@()delete(owner));owner.run();
            test.assertEqual(owner.State,"COMPLETED");records=owner.FrameCaptureReport.Records;
            test.assertNumElements(records,6);test.verifyEqual([records.Pass],[1,1,1,2,2,2]);
            test.verifyEqual([records.ObservationTime],[0,.005,.02,0,.005,.02],'AbsTol',3e-15);
            test.verifyTrue(owner.FrameCaptureReport.AllObservedNodesRetained);
            test.verifyNotEqual(owner.CapturedFrames{1}.GeometryId,owner.CapturedFrames{4}.GeometryId);
        end
        function stoppingRetainsOnlyReachedInterpolatedObservations(test)
            owner=transportOwner([0,.005,.015,.02]);test.addTeardown(@()delete(owner));
            subscription=addlistener(owner,'Changed',@stop);test.addTeardown(@()delete(subscription));
            value=owner.run();test.assertEqual(owner.State,"PARTIAL");
            % Diagnostic History need not contain time; the run owns the accepted clock.
            test.verifyEqual(value.Details.AcceptedBoundary.Time,.01,'AbsTol',3e-15);
            test.verifyEqual(owner.ObservationReport.Time,.01,'AbsTol',3e-15);
            test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],[0,.005],'AbsTol',3e-15);
            test.verifyEqual(owner.FrameCaptureReport.UnreachedTimes,[.015,.02]);
            test.verifyTrue(owner.CapturedFrames{2}.Capture.Interpolation);
            function stop(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'Boundary')&& ...
                        strcmp(owner.Progress.Boundary.Kind,'accepted')&&owner.Progress.AcceptedStep==1
                    owner.cancel();
                end
            end
        end
        function workerIpcPreservesRequestedTimeSupportAndPlainReferences(test)
            owner=transportOwner([0,.005,.015,.02]);test.addTeardown(@()delete(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()close(session));
            owner.queue(isolated=true,session=session,liveVisualization=false);
            await(owner,180);test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            test.assertNumElements(owner.CapturedFrames,4);
            test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],[0,.005,.015,.02],'AbsTol',3e-15);
            frame=owner.CapturedFrames{2};test.verifyEqual(frame.Capture.SourceTimes,[0,.01],'AbsTol',3e-15);
            test.verifyEqual(frame.Capture.AcceptedTime,.01,'AbsTol',3e-15);
            test.verifyEqual(frame.Data.Time,.005);test.verifyTrue(frame.Capture.Interpolation);
            test.verifyTrue(mdemat.utils.base.isPlainValue(owner.CapturedFrames));
            test.verifyFalse(owner.WorkerInfo.HasFigures);test.verifyEmpty(owner.ObservationErrors);
            test.verifyEqual(owner.Result.Details.DisplayFrames,owner.CapturedFrames);
        end
    end
end
function owner=heatOwner(nodes)
parameters=struct('plot',false,'resolution',4,'finalTime',.02,'dt',.01,'plotTimes',nodes);
owner=mdemat.application.experiment.ExperimentRun(mdemat.application.experiment.validateRequest("heatExample",parameters));
end
function owner=transportOwner(nodes,levels)
if nargin<2,levels=1;end
parameters=struct('plot',false,'method',"sldg",'integrator',"be",'dimension',1, ...
    'resolution',8,'degree',1,'levels',levels,'finalTime',.02,'dt',.01,'cfl',[], ...
    'verbose',0,'plotTimes',nodes);
owner=mdemat.application.experiment.ExperimentRun( ...
    mdemat.application.experiment.validateRequest("transportStudy",parameters),suppressNativePlot=true);
end
function await(owner,limit)
clock=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<limit
    owner.pollWorker();pause(.025);
end
assert(~ismember(owner.State,["QUEUED","RUNNING"]),'mdemat:test:ObservationTimeout','%s',failureText(owner));
end
function value=failureText(owner)
value="";if isfield(owner.Error,'Report'),value=string(owner.Error.Report);end
end
function close(session)
if isvalid(session),session.close();delete(session);end
end
function verifyReferenceSegment(test,reference,expected)
% The explicit [1,2] cell segment has exactly two physical points followed
% by the renderer's NaN break. Assert that topology rather than dropping NaNs.
x=reference.XData(:);y=reference.YData(:);
test.assertSize(x,[3,1]);test.assertSize(y,[3,1]);
test.verifyEqual(x(1:2),[0;1]);test.verifyTrue(isnan(x(3))&&isnan(y(3)));
test.verifyEqual(y(1:2),expected,'AbsTol',3e-15);
end
function deleteCreated(before)
figures=setdiff(findall(groot,'Type','figure'),before);delete(figures(isgraphics(figures)));
end
