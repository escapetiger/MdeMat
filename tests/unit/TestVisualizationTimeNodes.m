classdef TestVisualizationTimeNodes < matlab.unittest.TestCase
    % Observation samples preserve genuine accepted supports, never new steps.
    methods (Test)
        function timeNodeComparisonsScaleWithTheClockAndKeepZeroExact(test)
            % Exercise exact private production bytes in an owned namespace,
            % independently of any time integrator's own endpoint tolerance.
            [probe,guard]=privateTimeProbe(); %#ok<ASGLU> Exact copied private sources live only for this test.
            for scale=2.^[-900,-400,0,400,900]
                output=probe(scale*[1,2],scale*[.25,.5,1,1.5,2],scale*[.25,.5,1,1.5,2]);
                test.verifyEmpty(output.Requests{1});test.verifyEmpty(output.Requests{2});
                test.verifyEmpty(output.Requests{4});
                test.verifyEqual(output.Requests{3}.RequestedTimes/scale,1);
                test.verifyEqual(output.Requests{5}.RequestedTimes/scale,2);
                test.verifyEqual([output.Frames{1}.Capture.AcceptedTime, ...
                    output.Frames{2}.Capture.AcceptedTime]/scale,[1,2]);
                reset=probe(scale*[1,2],scale*[2,.5],scale*[2,.5]);
                test.verifyEqual(reset.Passes,[1,2]);test.verifyEmpty(reset.Requests{2});
            end
            tiny=probe(1e-18,[0,1e-20,1e-18],[0,1e-20,1e-18]);
            test.verifyEmpty(tiny.Requests{1});test.verifyEmpty(tiny.Requests{2});
            test.verifyEqual(tiny.Frames{1}.Capture.AcceptedTime,1e-18);
            smallest=eps(0);
            zero=probe([0,smallest],[0,smallest],[0,smallest]);
            test.verifyEqual(zero.Requests{1}.RequestedTimes,0);
            test.verifyEqual(zero.Requests{2}.RequestedTimes,smallest);
            test.verifyEqual(zero.Frames{1}.Capture.AcceptedTime,0);
            test.verifyError(@()probe(1e-18,1e-18,1e-20),'mdemat:experiment:CaptureTime');
            test.verifyError(@()probe(0,0,smallest),'mdemat:experiment:CaptureTime');
        end
        function invalidNodePlansAreRejectedBeforeNumericalExecution(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            invalid={[],[.02,.01],[.01,.01],[-.01,.01],[.01,Inf],ones(2),0:512};
            for index=1:numel(invalid)
                test.verifyError(@()owner.run(visualizationMode="timeNodes", ...
                    visualizationTimes=invalid{index}),'mdemat:experiment:VisualizationTimes');
                test.verifyEqual(owner.State,"IDLE");
            end
        end
        function crossedNodesUseDeclaredInterpolationWithActualAcceptedSupport(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            result=owner.run(visualizationMode="timeNodes", ...
                visualizationTimes=[0,.003,.007,.02,.025,.04,.2]);
            test.assertEqual(owner.State,"COMPLETED");
            verifyHeatFrames(test,owner,[0,.003,.007,.02,.025,.04]);
            test.verifyEqual(owner.CapturedFrames{1}.Capture.RequestedTimes,0);
            test.verifyEqual(owner.CapturedFrames{2}.Capture.RequestedTimes,.003);
            test.verifyEqual(owner.CapturedFrames{5}.Capture.RequestedTimes,.025);
            test.verifyEqual(owner.FrameCaptureReport.UnreachedTimes,.2);
            test.verifyFalse(owner.FrameCaptureReport.AllObservedNodesRetained);
            test.verifyEqual(result.Solution.Time,.04);
            test.verifyEqual(result.Details.DisplayFrames,owner.CapturedFrames);
            test.verifyEmpty(owner.ObservationErrors);
            test.verifyEmpty(owner.ObservationReport.ObservationErrors);
        end
        function observationDoesNotChangeTheOriginalNumericalResult(test)
            plain=heatRun();captured=heatRun();
            test.addTeardown(@()delete(plain));test.addTeardown(@()delete(captured));
            expected=plain.run();
            actual=captured.run(visualizationMode="timeNodes",visualizationTimes=[.005,.02,.04]);
            test.verifyEqual(actual.Solution.Values,expected.Solution.Values);
            test.verifyEqual(actual.Solution.Time,expected.Solution.Time);
            test.verifyEqual(mdemat.data.mesh.describeRepresentation(actual.Solution.Grid), ...
                mdemat.data.mesh.describeRepresentation(expected.Solution.Grid));
            test.verifyEqual(actual.Tables,expected.Tables);
            test.verifyEqual(actual.Report.Steps,expected.Report.Steps);
            test.verifyEqual(actual.Report.FinalTime,expected.Report.FinalTime);
            test.verifyEqual(actual.Report.Method,expected.Report.Method);
            test.verifyEmpty(plain.CapturedFrames);
            test.verifyFalse(isfield(expected.Details,'DisplayFrames'));
        end
        function partialAndPortableResultsKeepTheSameRequestedSnapshots(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            listener=addlistener(owner,'Changed',@stopFirstAccepted);
            test.addTeardown(@()delete(listener));
            partial=owner.run(visualizationMode="timeNodes",visualizationTimes=[.003,.02,.04]);
            test.assertEqual(owner.State,"PARTIAL");
            verifyHeatFrames(test,owner,.003);
            test.verifyEqual(partial.Solution.Time,.01);
            test.verifyEqual(owner.FrameCaptureReport.UnreachedTimes,[.02,.04]);
            portable=mdemat.application.experiment.portableResult(partial);
            restored=mdemat.application.experiment.restorePortableResult(portable);
            test.verifyEqual(restored.Details.DisplayFrames,owner.CapturedFrames);
            test.verifyEqual(restored.Details.FrameCaptureReport,owner.FrameCaptureReport);
            test.verifyTrue(mdemat.utils.base.isPlainValue(restored.Details.DisplayFrames));
            function stopFirstAccepted(~,~)
                if owner.State=="RUNNING"&&isfield(owner.Progress,'Boundary')&& ...
                        string(owner.Progress.Boundary.Kind)=="accepted"&& ...
                        owner.Progress.AcceptedStep==1&&~owner.CancelRequested
                    owner.cancel();
                end
            end
        end
        function aLocalQueuedRunRetainsItsNodeConfiguration(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            owner.queue(isolated=false,visualizationMode="timeNodes",visualizationTimes=[.005,.025]);
            await(owner,30);
            test.assertEqual(owner.State,"COMPLETED");verifyHeatFrames(test,owner,[.005,.025]);
        end
        function anUnplottedWorkerRetainsNodesAcrossTwoRealMethodPasses(test)
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()closeSession(session));
            owner=heatRun();test.addTeardown(@()delete(owner));
            owner.queue(isolated=true,session=session,liveVisualization=false, ...
                visualizationMode="timeNodes",visualizationTimes=[.003,.02,.025,.04]);
            await(owner,180);test.assertEqual(owner.State,"COMPLETED",failureText(owner));
            verifyHeatFrames(test,owner,[.003,.02,.025,.04]);
            test.verifyFalse(owner.WorkerInfo.HasFigures);
            test.verifyTrue(owner.ObservationReport.Visualization.Enabled);
            pid=owner.WorkerInfo.PID;
            parameters=struct('finalTime',.03,'implicitStep',.01,'plot',false,'methods',["Bdf2","Bdf3"]);
            request=mdemat.application.experiment.validateRequest("protheroRobinsonExample",parameters);
            second=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(second));
            second.queue(isolated=true,session=session,liveVisualization=false, ...
                visualizationMode="timeNodes",visualizationTimes=[.005,.02]);
            await(second,180);test.assertEqual(second.State,"COMPLETED",failureText(second));
            test.verifyEqual(second.WorkerInfo.PID,pid);
            records=second.FrameCaptureReport.Records;
            test.assertNumElements(records,4);
            test.verifyEqual([records.AcceptedTime],[.01,.02,.01,.02],'AbsTol',64*eps);
            test.verifyEqual([records.Pass],[1,1,2,2]);
            test.verifyEqual(string({records.Method}),["Bdf2","Bdf2","Bdf3","Bdf3"]);
            test.verifyTrue(second.FrameCaptureReport.AllObservedNodesRetained);
            for index=1:numel(second.CapturedFrames)
                frame=second.CapturedFrames{index};
                test.verifyEqual(frame.Data.Time,records(index).AcceptedTime);
                test.verifyEqual(frame.Data.X(end),records(index).AcceptedTime);
                test.verifyEqual(frame.Data.Y(1),1);
                test.verifyEqual(frame.Capture.RequestedTimes,records(index).RequestedTimes);
            end
            test.verifyEmpty(second.ObservationErrors);test.verifyFalse(second.WorkerInfo.HasFigures);
        end
        function repeatedOneStepCasesOfTheSameMethodRemainDistinct(test)
            parameters=struct('finalTime',.01,'implicitSteps',[.02,.015],'plot',false,'methods',"Be");
            request=mdemat.application.experiment.validateRequest("protheroRobinsonConvergenceStudy",parameters);
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            owner.run(visualizationMode="timeNodes",visualizationTimes=.005);
            test.assertEqual(owner.State,"COMPLETED");
            records=owner.FrameCaptureReport.Records;test.assertNumElements(records,2);
            test.verifyEqual([records.Pass],[1,2]);
            test.verifyEqual([records.AcceptedTime],[.01,.01],'AbsTol',64*eps);
            test.verifyEqual(string({records.Method}),["Be","Be"]);
            test.verifyTrue(owner.FrameCaptureReport.AllObservedNodesRetained);
            test.verifyEqual(owner.FrameCaptureReport.Passes(1).CapturedNodeCount,1);
            test.verifyEqual(owner.FrameCaptureReport.Passes(2).CapturedNodeCount,1);
        end
        function packetMemoryLimitIsVisibleAndNeverStopsTheMathematics(test)
            parameters=struct('plot',false,'resolution',60000, ...
                'finalTime',.512,'dt',.001);
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",parameters));
            test.addTeardown(@()delete(owner));
            result=owner.run(maxPlotPoints=64000,visualizationMode="timeNodes", ...
                visualizationTimes=(1:512)*.001);
            test.assertEqual(owner.State,"COMPLETED");
            report=owner.FrameCaptureReport;
            test.verifyTrue(report.RetentionLimitReached);
            test.verifyLessThanOrEqual(report.RetainedBytes,128*1024^2);
            test.verifyGreaterThan(report.CapturedFrameCount,0);
            test.verifyLessThan(report.CapturedFrameCount,512);
            test.verifyNotEmpty(report.UnreachedTimes);
            test.verifyTrue(contains(report.RetentionError,"CaptureMemoryLimit"));
            test.verifyTrue(any(contains(owner.ObservationErrors,"CaptureMemoryLimit")));
            test.verifyEqual(result.Solution.Time,.512);
            test.verifyTrue(all(isfinite(result.Solution.Values)));
            plain=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",parameters));
            test.addTeardown(@()delete(plain));
            expected=plain.run(maxPlotPoints=64000);
            test.verifyEqual(result.Solution.Values,expected.Solution.Values, ...
                'Exceeding an observation budget must not change any accepted numerical value.');
        end
    end
end

function owner=heatRun()
request=mdemat.application.experiment.validateRequest("heatExample", ...
    struct('plot',false,'resolution',4,'finalTime',.04,'dt',.01));
owner=mdemat.application.experiment.ExperimentRun(request);
end
function verifyHeatFrames(test,owner,times)
test.assertNumElements(owner.CapturedFrames,numel(times));
test.verifyEqual([owner.FrameCaptureReport.Records.ObservationTime],times,'AbsTol',64*eps);
h=2*pi/4;rate=4*sin(h/2)^2/h^2;
for index=1:numel(times)
    frame=owner.CapturedFrames{index};time=times(index);
    test.verifyEqual(frame.Data.Time,time,'AbsTol',64*eps);
    test.verifyGreaterThanOrEqual(frame.Capture.AcceptedTime+64*eps,frame.Data.Time);
    test.verifyTrue(mdemat.utils.base.isPlainValue(frame));
    x=frame.Data.Samples.Axes{1};position=time/.01;
    left=floor(position+32*eps(max(1,position)));fraction=position-left;
    if abs(fraction)<64*eps,fraction=0;end
    a=(1+.01*rate)^(-left);b=(1+.01*rate)^(-left-1);
    expected=((1-fraction)*a+fraction*b)*sin(x);
    test.verifyEqual(frame.Data.Samples.Values,expected,'AbsTol',3e-13);
    test.verifyTrue(all(frame.Capture.RequestedTimes<=time+64*eps));
end
end
function await(owner,seconds)
started=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(started)<seconds
    if owner.WorkerInfo.Isolated,owner.pollWorker();end
    pause(.025);
end
assert(~ismember(owner.State,["QUEUED","RUNNING"]),'mdemat:test:NodeCaptureTimeout', ...
    'Timed out waiting for accepted observation nodes. %s',failureText(owner));
end
function text=failureText(owner)
text="";if isfield(owner.Error,'Report'),text=string(owner.Error.Report);end
end
function closeSession(session)
if isvalid(session),session.close();delete(session);end
end
function [probe,guard]=privateTimeProbe()
name='mdematPrivateTimeNodeProbe';
assert(isempty(which(name)),'mdemat:test:OwnedProbe','The owned test probe must not shadow another function.');
directory=tempname;mkdir(directory);mkdir(fullfile(directory,'private'));
original=path;guard=onCleanup(@()removeTimeProbe(directory,original));
source=fullfile(mdemat.utils.environment.toolboxRoot(),'+mdemat','+application','+experiment','private');
for file=["frameCapturePolicy.m","frameCaptureRequest.m","retainCapturedFrame.m","validateCapturedTime.m"]
    destination=fullfile(directory,'private',file);copyfile(fullfile(source,file),destination);
    assert(isequal(fileread(destination),fileread(fullfile(source,file))), ...
        'mdemat:test:OwnedProbe','The private numerical probe must use unchanged production source.');
end
lines=["function output=mdematPrivateTimeNodeProbe(nodes,accepted,stored)"; ...
    "state=frameCapturePolicy(""timeNodes"",nodes);"; ...
    "event=struct('Kind','accepted','Method',""probe"");"; ...
    "requests=cell(size(accepted));passes=zeros(size(accepted));"; ...
    "for index=1:numel(accepted)"; ...
    "    [state,requests{index}]=frameCaptureRequest(state,accepted(index),event);"; ...
    "    passes(index)=state.Pass;"; ...
    "    if ~isempty(requests{index})"; ...
    "        frame=struct('Data',struct('Time',stored(index)));"; ...
    "        [state,~,~]=retainCapturedFrame(state,frame,requests{index});"; ...
    "    end"; ...
    "end"; ...
    "output=struct('Requests',{requests},'Passes',passes,'Frames',{state.Frames});"; ...
    "end"];
stream=fopen(fullfile(directory,[name,'.m']),'w');
assert(stream>=0,'mdemat:test:OwnedProbe','The owned mathematical probe could not be created.');
writer=onCleanup(@()fclose(stream));fprintf(stream,'%s\n',char(join(lines,newline)));clear writer
addpath(directory,'-begin');probe=str2func(name);
end
function removeTimeProbe(directory,original)
path(original);clear mdematPrivateTimeNodeProbe
if isfolder(directory),rmdir(directory,'s');end
end
