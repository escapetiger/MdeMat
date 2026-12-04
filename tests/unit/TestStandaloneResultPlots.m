classdef TestStandaloneResultPlots < matlab.unittest.TestCase
    % Real no-output calls must leave independent scientific figures alive.
    properties (TestParameter)
        PlotKind={"field","error"}
    end
    methods (Test)
        function lazyGraphicsOperationsStayEmptyUntilThereIsARealFrame(test)
            figures=findall(groot,'Type','figure');
            owner=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()deleteIfValid(owner));
            owner.setView("surface");owner.setView("xy");owner.close();owner.close();owner.show();
            test.verifyEmpty(owner.Figures);test.verifyEqual(findall(groot,'Type','figure'),figures);
            test.verifyError(@()owner.export("no-frame.png"),'mdemat:experiment:PlotClosed');
            delete(owner);test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
        function noOutputAndClearedOutputKeepTheActualFigure(test,PlotKind)
            figures=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(figures));
            caller=mdemat.utils.visual.createFigure(visible="off",name="plot lifetime caller");
            set(groot,'CurrentFigure',caller);
            [result,view]=retainedResult(PlotKind);
            before=findall(groot,'Type','figure');
            invokeWithoutOutput(result,view);
            drawnow;first=setdiff(findall(groot,'Type','figure'),before);
            test.assertNumElements(first,1,'A normal no-output plot call must retain its Figure.');
            test.verifyTrue(isappdata(first,'MdeMatResultPlotOwner'));
            test.verifyTrue(isvalid(getappdata(first,'MdeMatResultPlotOwner')));
            test.verifyEqual(get(groot,'CurrentFigure'),caller);
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            second=output.Figures;clear output
            drawnow;test.verifyTrue(isgraphics(second,'figure'));
            test.verifyTrue(isvalid(getappdata(second,'MdeMatResultPlotOwner')));
            delete(first);delete(second);drawnow;
            test.verifyTrue(isgraphics(caller));test.verifyEqual(get(groot,'CurrentFigure'),caller);
        end
        function explicitOwnerReleaseAndRepeatedCloseShowRemainExact(test,PlotKind)
            figures=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(figures));
            [result,view]=retainedResult(PlotKind);
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            owner=output.Owner;test.addTeardown(@()deleteIfValid(owner));
            first=output.Figures;clear output
            test.verifyEqual(getappdata(first,'MdeMatResultPlotOwner'),owner);
            owner.close();owner.close();test.verifyFalse(isgraphics(first));
            owner.show();second=owner.Figure;
            test.verifyTrue(isgraphics(second));test.verifyEqual(getappdata(second,'MdeMatResultPlotOwner'),owner);
            % Deleting a native figure is also supported while a caller
            % explicitly retains the renderer and may later show it again.
            delete(second);drawnow;test.verifyTrue(isvalid(owner));
            owner.show();third=owner.Figure;test.verifyTrue(isgraphics(third));
            test.verifyEqual(getappdata(third,'MdeMatResultPlotOwner'),owner);
            delete(owner);drawnow;test.verifyFalse(isgraphics(third));
            test.verifyNumElements(setdiff(findall(groot,'Type','figure'),figures),0);
        end
        function theActualPlotButtonRetainsItsFieldAndErrorWithoutAnOutput(test)
            figures=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(figures));
            caller=mdemat.utils.visual.createFigure(visible="off",name="button lifetime caller");
            set(groot,'CurrentFigure',caller);
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("anisotropicEllipticExample");app.setParameters(struct());
            run=app.runSelected(queued=false);test.assertEqual(run.State,"COMPLETED");
            presentation=mdemat.application.experiment.resultPresentation(run.Result);
            kinds=string({presentation.Views.Kind});
            field=find(ismember(kinds,["fem","fdm"]),1);errorView=find(kinds=="table",1);
            test.assertNotEmpty(field);test.assertNotEmpty(errorView);
            callback=app.Controls.PlotView.ButtonPushedFcn;
            plots=gobjects(1,2);indices=[field,errorView];
            for k=1:2
                descriptor=presentation.Views(indices(k));
                app.Controls.Views.Value=char(descriptor.Id);
                before=findall(groot,'Type','figure');errors=numel(app.InterfaceErrors);
                callback(app.Controls.PlotView,[]); % The real callback discards the method's output.
                drawnow;new=setdiff(findall(groot,'Type','figure'),before);
                test.assertNumElements(new,1,'A successful real button callback must leave its plot open.');
                test.verifyEqual(numel(app.InterfaceErrors),errors);
                test.verifyTrue(isvalid(getappdata(new,'MdeMatResultPlotOwner')));
                test.verifyEqual(string(new.Visible),"on");test.verifyEqual(get(groot,'CurrentFigure'),new);
                plots(k)=new;
                if k==2
                    expected=mdemat.application.experiment.resultViewData(run.Result,descriptor, ...
                        maxPoints=app.Controls.PlotBudget.Value);
                    axes=findall(new,'Type','axes');
                    if expected.Stem,artists=findall(axes,'Type','stem');
                    else,artists=findall(axes,'Type','line');end
                    test.assertNumElements(artists,1);
                    test.verifyEqual(artists.XData(:),expected.X(:));test.verifyEqual(artists.YData(:),expected.Y(:));
                end
            end
            app.close();drawnow;
            test.verifyTrue(all(isgraphics(plots)),'Requested independent plots outlive the experiment window.');
            test.verifyTrue(isgraphics(caller));
        end
        function curveScalesCategoriesAndSeriesChangesReuseTheActualArtist(test)
            figures=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(figures));
            [result,view]=retainedResult("error");
            frame=mdemat.application.experiment.resultFrame(result,view);
            frame.SeriesKey="be";
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()deleteIfValid(plot));
            plot.update(frame,drawMode="flush");figure=plot.Figure;axes=findall(figure,'Type','axes');
            artist=findall(axes,'Type','line');test.assertNumElements(artist,1);
            marker=artist.Marker;
            for scale=["linear","loglog","semilogy","semilogx"]
                frame.Data.Scale=scale;plot.update(frame,drawMode="flush");
                expectedX="linear";expectedY="linear";
                if ismember(scale,["loglog","semilogx"]),expectedX="log";end
                if ismember(scale,["loglog","semilogy"]),expectedY="log";end
                test.verifyEqual(string(axes.XScale),expectedX);test.verifyEqual(string(axes.YScale),expectedY);
                test.verifyEqual(findall(axes,'Type','line'),artist);test.verifyEqual(artist.Marker,marker);
            end
            frame.SeriesKey="exrk4";plot.update(frame,drawMode="flush");
            attributes=mdemat.utils.visual.curveStyle(mdemat.utils.visual.plotStyle(),key="exrk4");
            color=char(erase(string(attributes.Color),"#"));
            expectedColor=reshape(hex2dec(reshape(color,2,[]).'),1,[])/255;
            test.verifyEqual(artist.Color,expectedColor,'AbsTol',eps);
            test.verifyEqual(plot.Figure,figure);test.verifyEqual(plot.Statistics.GeometryBuilds,1);
            frame.Data.Scale="linear";frame.Data.X=1:3;
            frame.Data.XTicks=[1,2,3];frame.Data.XTickLabels=["BE","RK4","SDIRK2"];
            plot.update(frame,drawMode="flush");
            test.verifyEqual(axes.XTick,[1,2,3]);test.verifyEqual(string(axes.XTickLabel(:)),frame.Data.XTickLabels(:));
            frame.Data.XTicks=[];frame.Data.XTickLabels=[];plot.update(frame,drawMode="flush");
            test.verifyEqual(string(axes.XTickMode),"auto");test.verifyEqual(string(axes.XTickLabelMode),"auto");
        end
        function aRealAcceptedTrajectoryErrorCanBeSelectedAndRetainedOnStop(test)
            figures=findall(groot,'Type','figure');
            request=mdemat.application.experiment.validateRequest("protheroRobinsonExample", ...
                struct('methods',"Exrk4",'plot',false, ...
                'finalTime',10,'explicitStep',.0001));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()deleteIfValid(owner));
            owner.queue(isolated=true,autoPoll=false,liveVisualization=true,visualizationInterval=.1);
            clock=tic;
            startupPhaseTrace("Queued",owner);
            while owner.FrameSequence==0&&ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<180
                pause(.05);owner.pollWorker();
            end
            startupPhaseTrace("BeforeFrameAssert",owner);
            test.assertGreaterThan(owner.FrameSequence,0,workerFailure(owner));
            choices=owner.LiveViews;index=find(string({choices.Kind})=="trajectoryError",1);
            test.assertNotEmpty(index,'The real accepted trajectory must expose its saved exact-reference error.');
            id=string(choices(index).Id);owner.selectLiveView(id);sequence=owner.ViewRequestSequence;
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<180
                pause(.05);owner.pollWorker();
                if isfield(owner.LatestFrame,'SelectionSequence')&&owner.LatestFrame.SelectionSequence==sequence,break;end
            end
            test.assertEqual(owner.State,"RUNNING",workerFailure(owner));
            test.verifyEqual(string(owner.LatestFrame.Kind),"trajectoryError");
            test.verifyEqual(string(owner.LatestFrame.ViewId),id);
            owner.cancel();
            while ismember(owner.State,["QUEUED","RUNNING"])&&toc(clock)<180,pause(.05);owner.pollWorker();end
            test.assertEqual(owner.State,"PARTIAL",workerFailure(owner));
            presentation=mdemat.application.experiment.resultPresentation(owner.PartialResult);
            view=presentation.Views(find(string({presentation.Views.Id})==id,1));test.assertNotEmpty(view);
            expected=mdemat.application.experiment.resultViewData(owner.PartialResult,view,maxPoints=12000);
            test.verifyEqual(owner.LatestFrame.Data.X,expected.X);test.verifyEqual(owner.LatestFrame.Data.Y,expected.Y);
            test.verifyEqual(owner.LatestFrame.Data.Time,owner.PartialResult.Solution.Time);
            test.verifyEmpty(owner.ObservationErrors);test.verifyFalse(owner.WorkerInfo.HasFigures);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
        end
    end
end

function [result,view]=retainedResult(kind)
if kind=="field"
    mesh=mdemat.data.mesh.Grid({[0,.2,.6,1]});
    result=mdemat.common.execution.exampleResult("parabolic","field","structured", ...
        solution=struct('Grid',mesh,'Values',[1;2;4;3],'Time',.25));
    p=mdemat.application.experiment.resultPresentation(result);view=p.Views(1);
else
    accuracy=table([.5;.25;.125],[.125;.015625;.001953125],'VariableNames',{'H','L2'});
    accuracy.Properties.UserData=struct('Mode',"space",'RateAxis',"h");
    result=mdemat.common.execution.exampleResult("elliptic","space","structured",tables=struct('Accuracy',accuracy));
    p=mdemat.application.experiment.resultPresentation(result);view=p.Views(1);
end
end
function closeNewFigures(before)
figures=setdiff(findall(groot,'Type','figure'),before);delete(figures(isgraphics(figures)));
end
function deleteIfValid(value)
if isvalid(value),delete(value);end
end
function invokeWithoutOutput(result,view)
% A bare command in the test's workspace can leave an implicit ans which
% itself retains the returned Owner. End the actual no-output caller scope.
mdemat.application.experiment.plotResultView(result,view,visible="off");
end
function text=workerFailure(owner)
text=string(owner.FrameError);
if isfield(owner.Error,'Report'),text=text+newline+string(owner.Error.Report);end
end

function startupPhaseTrace(phase,owner)
% Optional tests-only worker evidence. No numerical result access or UI yield.
file=getenv('MDEMAT_GUI_WORKER_PHASE_LOG');if isempty(file),return;end
record=struct('Case',"TestStandaloneResultPlots/aRealAcceptedTrajectoryErrorCanBeSelectedAndRetainedOnStop", ...
    'Phase',string(phase),'PID',feature('getpid'),'LocalTime',datestr(now,'yyyy-mm-ddTHH:MM:SS.FFF'), ...
    'State',string(owner.State),'ElapsedSeconds',owner.ElapsedSeconds, ...
    'WorkerInfo',owner.WorkerInfo,'Error',owner.Error,'FrameError',string(owner.FrameError));
line=jsonencode(record);stream=fopen(file,'a');
if stream>=0,fprintf(stream,'%s\n',line);fclose(stream);
else,fprintf('GUI_WORKER_STARTUP_PHASE_WRITE_FAILED\n');end
fprintf('GUI_WORKER_STARTUP_PHASE %s\n',line);
end
