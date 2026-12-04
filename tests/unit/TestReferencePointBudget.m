classdef TestReferencePointBudget < matlab.unittest.TestCase
    % The display budget belongs to the invocation, including its final capture.
    methods (Test)
        function liveAndRetainedReferencesUseTheSameActualNodeBudget(test)
            control=mdemat.common.execution.RunControl();
            scope=mdemat.common.execution.controlScope(control); %#ok<NASGU> Own the trusted execution scope.
            control.addVisualization('ReferencePointBudget',32000);
            control.addVisualization('ReferenceSampler',plainSource());
            [result,view]=nodalResult();original=result;
            frame=mdemat.application.experiment.captureReferenceFrame(result,view,maxPoints=32000);
            retained=mdemat.application.experiment.captureReferenceResult(result);
            test.assertNumElements(frame.Data.References,1);
            test.assertNumElements(retained.Details.References,1);
            test.verifyEqual(retained.Details.References,frame.Data.References);
            test.verifyNumElements(retained.Details.References.Samples.Values,13001);
            test.verifyEqual(retained.Details.References.Samples.Axes{1},linspace(2,5,13001));
            test.verifyEqual(retained.Details.References.Time,.37);
            x=retained.Details.References.Samples.Axes{1};
            test.verifyEqual(retained.Details.References.Samples.Values,2+sin(2*x)+.37);
            test.verifyEqual(retained.Solution,original.Solution);
            test.verifyEqual(original.Details,struct());
            test.verifyTrue(mdemat.utils.base.isPlainValue(retained.Details.References));
            test.verifyFalse(isfield(retained.Details,'ReferenceErrors'));
            test.verifyEmpty(control.ObservationErrors);
        end
        function actualHeatCompletionRetainsEveryDeclaredPeriodicNode(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            result=owner.run(maxPlotPoints=32000);
            test.assertEqual(owner.State,"COMPLETED");
            verifyHeatReference(test,result,.002);
            test.verifyEmpty(owner.ObservationErrors);
            test.verifyEmpty(owner.ObservationReport.ObservationErrors);
        end
        function aStoppedHeatRunRetainsTheSameBudgetAndOnlyPlainComparisons(test)
            owner=heatRun();test.addTeardown(@()delete(owner));lastFrame=struct();
            listener=addlistener(owner,'Changed',@captureAndStop);test.addTeardown(@()delete(listener));
            result=owner.run(maxPlotPoints=32000);
            test.assertEqual(owner.State,"PARTIAL");
            verifyHeatReference(test,result,.001);
            test.verifyEmpty(owner.ObservationErrors);
            test.verifyEmpty(owner.ObservationReport.ObservationErrors);
            test.verifyFalse(isfield(result.Visualization,'ReferenceSampler'));
            test.verifyFalse(isfield(result.Visualization,'LastReference'));
            test.assertTrue(isfield(lastFrame,'Data'),'The genuine recovered accepted field must have been observed.');
            test.verifyEqual(result.Details.References,lastFrame.Data.References);
            function captureAndStop(~,~)
                if owner.State~="RUNNING"||~isfield(owner.Progress,'Boundary'),return;end
                kind=string(owner.Progress.Boundary.Kind);
                if kind=="sampled"&&isempty(fieldnames(lastFrame))
                    accepted=mdemat.application.experiment.acceptedResult(owner);
                    presentation=mdemat.application.experiment.resultPresentation(accepted);
                    view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
                    if ~isempty(view)
                        lastFrame=mdemat.application.experiment.captureReferenceFrame(accepted,view,maxPoints=32000);
                    end
                end
                if kind=="accepted"&&owner.Progress.AcceptedStep==1&&~owner.CancelRequested
                    owner.cancel();
                end
            end
        end
        function localEventThreadQueuePassesItsRequestedBudgetToTheSource(test)
            owner=heatRun();test.addTeardown(@()delete(owner));
            owner.queue(isolated=false,maxPlotPoints=32000);
            started=tic;
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(started)<30,pause(.025);end
            test.assertEqual(owner.State,"COMPLETED");
            verifyHeatReference(test,owner.Result,.002);
            test.verifyEmpty(owner.ObservationErrors);
            test.verifyEmpty(owner.ObservationReport.ObservationErrors);
        end
        function independentCliCaptureKeepsItsExplicitDefaultLimit(test)
            [result,~]=nodalResult();
            retained=mdemat.application.experiment.captureReferenceResult(result,source=plainSource());
            test.verifyFalse(isfield(retained.Details,'References'));
            test.assertTrue(isfield(retained.Details,'ReferenceErrors'));
            test.verifyTrue(all(contains(retained.Details.ReferenceErrors,"mdemat:experiment:PlotBudget")));
            test.verifyEqual(retained.Solution,result.Solution);
        end
    end
end
function owner=heatRun()
parameters=struct('method',"fdm",'resolution',13000,'finalTime',.002,'dt',.001, ...
    'plot',false,'outputDirectory',"");
owner=mdemat.application.experiment.ExperimentRun( ...
    mdemat.application.experiment.validateRequest("heatExample",parameters));
end
function verifyHeatReference(test,result,time)
test.verifyFalse(isfield(result.Details,'ReferenceErrors'));
test.assertTrue(isfield(result.Details,'References'));
reference=result.Details.References;test.assertNumElements(reference,1);
test.verifyEqual(reference.Time,time,'AbsTol',eps);
test.verifyEqual(result.Solution.Time,time,'AbsTol',eps);
test.verifyEqual(reference.Samples.Axes{1},result.Solution.Grid.Vertices{1});
test.verifyNumElements(reference.Samples.Values,13001);
x=reference.Samples.Axes{1};
test.verifyEqual(reference.Samples.Values,exp(-time)*sin(x),'AbsTol',3e-14);
test.verifyTrue(mdemat.utils.base.isPlainValue(reference));
presentation=mdemat.application.experiment.resultPresentation(result);
view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
data=mdemat.application.experiment.resultViewData(result,view,maxPoints=32000);
test.verifyEqual(data.Time,reference.Time);test.verifyEqual(data.References,reference);
test.verifyEqual(data.Samples.Values,[result.Solution.Values;result.Solution.Values(1,:)].');
end
function source=plainSource()
source=struct('Fields',"Values",'Label',"解析参考",'Kind',"analytic",'Sample',@knownReference);
end
function values=knownReference(request)
x=request.Samples.Axes{1};values=2+sin(2*x)+request.Time;
end
function [result,view]=nodalResult()
grid=mdemat.data.mesh.Grid({linspace(2,5,13001)});x=grid.Vertices{1};
result=mdemat.common.execution.exampleResult("parabolic","budget","structured", ...
    solution=struct('Grid',grid,'Values',cos(x(:))+.37,'Time',.37));
presentation=mdemat.application.experiment.resultPresentation(result);
view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
end
