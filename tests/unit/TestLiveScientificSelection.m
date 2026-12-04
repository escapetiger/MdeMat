classdef TestLiveScientificSelection < matlab.unittest.TestCase
    % Exercise the actual numerical process and its selected physical frames.
    methods (Test)
        function standaloneOdeFramesBorrowTheOriginalAcceptedTrajectory(test)
            figures=findall(groot,'Type','figure');
            request=mdemat.application.experiment.validateRequest("vanDerPolExample", ...
                struct('methods',"Exrk4",'plot',false, ...
                'finalTime',100,'explicitStep',.0001));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()release(owner));
            owner.queue(isolated=true,autoPoll=false,liveVisualization=true,visualizationInterval=.1);
            awaitFrame(owner,0,180);frame=owner.LatestFrame;
            test.assertEqual(owner.State,"RUNNING",failureText(owner));
            test.verifyEqual(string(frame.Kind),"trajectory");
            test.verifyGreaterThan(numel(frame.Data.X),1);
            test.verifyEqual(frame.Data.X(1),0);test.verifyEqual(frame.Data.Time,frame.Data.X(end));
            test.verifyEqual(frame.Data.Y(1),2);
            test.verifyEqual(strlength(string(frame.SourceStamp)),64);
            choices=owner.LiveViews;phase=find(string({choices.Kind})=="phase",1);test.assertNotEmpty(phase);
            owner.selectLiveView(string(choices(phase).Id));requested=owner.ViewRequestSequence;
            awaitSelection(owner,requested,180);test.verifyEqual(string(owner.LatestFrame.Kind),"phase");
            owner.cancel();awaitDone(owner,180);test.assertEqual(owner.State,"PARTIAL",failureText(owner));
            solution=owner.PartialResult.Solution;
            test.verifyEqual(solution.Times(end),solution.Time);
            test.verifyEqual(solution.Trajectory(:,end),solution.U);
            presentation=mdemat.application.experiment.resultPresentation(owner.PartialResult);
            descriptor=presentation.Views(find(string({presentation.Views.Id})==string(owner.LatestFrame.ViewId),1));
            test.assertNotEmpty(descriptor);
            expected=mdemat.application.experiment.resultViewData(owner.PartialResult,descriptor,maxPoints=12000);
            test.verifyEqual(owner.LatestFrame.Data.X,expected.X);test.verifyEqual(owner.LatestFrame.Data.Y,expected.Y);
            test.verifyEqual(owner.LatestFrame.Data.Time,solution.Time);
            test.verifyEqual(owner.LatestFrame.SelectionSequence,requested);
            test.verifyEmpty(owner.ObservationErrors);test.verifyFalse(owner.WorkerInfo.HasFigures);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
        function reflectedDirectionsSwitchWithoutChangingTheNumericalContract(test)
            figures=findall(groot,'Type','figure');
            [~,source]=mdemat.application.experiment.refreshExampleCatalog();
            request=mdemat.application.experiment.validateRequest("reflectionTransportStudy", ...
                struct('experiment',"benchmark",'method',"sldg",'plot',false, ...
                'dimension',2,'resolution',[2,2],'degree',1,'meshGrading',[1.4,1.7], ...
                'finalTime',100,'dt',.005));
            owner=mdemat.application.experiment.ExperimentRun(request,sourceStamp=source.Stamp);
            test.addTeardown(@()release(owner));
            session=mdemat.application.experiment.WorkerSession();test.addTeardown(@()release(session));
            owner.queue(isolated=true,session=session,autoPoll=false,liveVisualization=true,visualizationInterval=.1);
            awaitFrame(owner,0,180);first=owner.LatestFrame;
            test.assertEqual(owner.State,"RUNNING",failureText(owner));
            test.verifyGreaterThanOrEqual(numel(owner.LiveViews),5,'Density and every one of the four directions must be available.');
            test.verifyEqual(first.SourceStamp,source.Stamp);test.verifyEqual(first.SelectionSequence,0);
            test.verifySubstring(first.Title,'density');
            % The menu also contains genuine reference views now. Select the
            % fourth numerical velocity explicitly, retaining this test's
            % direction-switch and unchanged-spatial-geometry contract.
            ids=string({owner.LiveViews.Id});kinds=string({owner.LiveViews.Kind});
            direction=find(kinds=="fem"&contains(ids,":U:4:"),1);
            test.assertNotEmpty(direction);
            selected=ids(direction);test.verifyNotEqual(selected,string(first.ViewId));
            owner.selectLiveView(selected);requested=owner.ViewRequestSequence;
            test.verifyGreaterThan(requested,0);awaitSelection(owner,requested,180);
            test.verifyEqual(string(owner.LatestFrame.ViewId),selected);
            test.verifyEqual(owner.LatestFrame.GeometryId,first.GeometryId,'Changing a direction does not change its spatial geometry.');
            if ispc
                % A real Windows reader temporarily denies destination
                % replacement. Publication must retry its already-saved
                % candidate, without dropping the previous accepted record.
                stream=java.io.FileInputStream(char(fullfile(owner.WorkerInfo.Directory,'view.mat')));
                streamGuard=onCleanup(@()stream.close());
                readerTimer=timer('ExecutionMode','singleShot','StartDelay',.05, ...
                    'Name','MdeMat IPC reader lease','TimerFcn',@(~,~)stream.close());
                timerGuard=onCleanup(@()releaseTimer(readerTimer));start(readerTimer);
                owner.selectLiveView(selected);requested=owner.ViewRequestSequence;
                clear timerGuard streamGuard
                awaitSelection(owner,requested,180);
            end
            owner.cancel();awaitDone(owner,180);test.assertEqual(owner.State,"PARTIAL",failureText(owner));
            test.verifyEqual(owner.LatestFrame.SelectionSequence,requested);
            test.verifyEqual(owner.LatestFrame.SourceStamp,source.Stamp);
            test.verifyEqual(owner.LatestFrame.Data.Time,owner.PartialResult.Solution.Time);
            presentation=mdemat.application.experiment.resultPresentation(owner.PartialResult);
            descriptor=presentation.Views(find(string({presentation.Views.Id})==selected,1));test.assertNotEmpty(descriptor);
            expected=mdemat.application.experiment.resultViewData(owner.PartialResult,descriptor,maxPoints=12000);
            test.verifyEqual(owner.LatestFrame.Data.Samples,expected.Samples);
            test.verifyEqual(owner.ObservationReport.Visualization.GeometryWrites,1);
            test.verifyTrue(owner.ObservationReport.Visualization.FinalFrameCaptured);
            test.verifyEmpty(owner.ObservationErrors);test.verifyEmpty(fieldnames(owner.Error));
            test.verifyFalse(owner.WorkerInfo.HasFigures);test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
    end
end

function awaitFrame(owner,after,seconds)
clock=tic;
while owner.FrameSequence<=after&&ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<seconds
    pause(.05);owner.pollWorker();
end
assert(owner.FrameSequence>after,'mdemat:test:LiveFrameTimeout','No accepted physical frame arrived. %s',failureText(owner));
end
function awaitSelection(owner,sequence,seconds)
clock=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<seconds
    pause(.05);owner.pollWorker();
    if isfield(owner.LatestFrame,'SelectionSequence')&&owner.LatestFrame.SelectionSequence==sequence,return;end
end
error('mdemat:test:LiveSelectionTimeout','The selected physical variable was not published. %s',failureText(owner));
end
function awaitDone(owner,seconds)
clock=tic;
while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<seconds,pause(.05);owner.pollWorker();end
assert(~ismember(owner.State,["QUEUED","RUNNING"]),'mdemat:test:LiveStopTimeout','The numerical process did not stop.');
end
function text=failureText(owner)
text=string(owner.FrameError);
if isfield(owner.Error,'Report'),text=text+newline+string(owner.Error.Report);end
end
function release(value)
if isvalid(value),delete(value);end
end
function releaseTimer(value)
if isvalid(value)
    if strcmp(value.Running,'on'),stop(value);end
    delete(value);
end
end
