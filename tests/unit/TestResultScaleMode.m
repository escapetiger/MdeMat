classdef TestResultScaleMode < matlab.unittest.TestCase
    % Genuine display limits must reveal scale/shift instead of renormalizing it.
    methods (Test)
        function decayKeepsTheFirstColorDomainAndShiftExpandsIt(test)
            frame=spatialFrame();
            automatic=mdemat.application.experiment.ResultPlot(visible="off");
            cumulative=mdemat.application.experiment.ResultPlot(visible="off");
            test.addTeardown(@()delete(automatic));test.addTeardown(@()delete(cumulative));
            cumulative.setScaleMode("expand");
            automatic.update(frame,drawMode="none");cumulative.update(frame,drawMode="none");
            autoAxes=findall(automatic.Figure,'Type','axes');axes=findall(cumulative.Figure,'Type','axes');
            initial=axes.CLim;test.verifyEqual(initial,autoAxes.CLim);
            artist=findall(cumulative.Figure,'Tag','MdeMatNumeric');figure=cumulative.Figure;
            decay=frame;decay.Data.Samples.Values=.1*frame.Data.Samples.Values;decay.Data.Time=1;
            automatic.update(decay,drawMode="none");cumulative.update(decay,drawMode="none");
            test.verifyEqual(axes.CLim,initial);
            test.verifyEqual(autoAxes.CLim,.1*initial,'AbsTol',1e-14);
            test.verifyEqual(artist.CData,reshape(decay.Data.Samples.Values,size(artist.CData)));
            shifted=decay;shifted.Data.Samples.Values=10+decay.Data.Samples.Values;shifted.Data.Time=2;
            automatic.update(shifted,drawMode="none");cumulative.update(shifted,drawMode="none");
            test.verifyEqual(autoAxes.CLim,10+.1*initial,'AbsTol',1e-13);
            test.verifyLessThanOrEqual(axes.CLim(1),min(frame.Data.Samples.Values));
            test.verifyGreaterThanOrEqual(axes.CLim(2),max(shifted.Data.Samples.Values));
            test.verifyEqual(cumulative.Figure,figure);test.verifyEqual(findall(figure,'Tag','MdeMatNumeric'),artist);
            test.verifyEqual(cumulative.Statistics.GeometryBuilds,1);
            test.verifyEqual(artist.CData,reshape(shifted.Data.Samples.Values,size(artist.CData)));
        end
        function trajectoryKeepsAmplitudeHistoryAndRealTimeAxis(test)
            [frame,result,view]=trajectoryFrame();
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.setScaleMode("expand");plot.update(frame,drawMode="none");
            axes=findall(plot.Figure,'Type','axes');initial=axes.YLim;
            artist=findall(plot.Figure,'Tag','MdeMatNumeric');
            result.Report.History=struct('time',[0,1,2],'value',[0,.1,.2]);
            next=mdemat.application.experiment.resultFrame(result,view,previous=frame);
            plot.update(next,drawMode="none");
            test.verifyEqual(axes.YLim,initial);test.verifyGreaterThanOrEqual(axes.XLim(2),2);
            test.verifyEqual(artist.XData,[0,1,2]);test.verifyEqual(artist.YData,[0,.1,.2]);
            result.Report.History.value=[0,2,4];
            next=mdemat.application.experiment.resultFrame(result,view,previous=next);
            plot.update(next,drawMode="none");
            test.verifyLessThanOrEqual(axes.YLim(1),0);test.verifyGreaterThanOrEqual(axes.YLim(2),4);
            plot.setScaleMode("auto");test.verifyEqual(string(axes.YLimMode),"auto");
            test.verifyEqual(string(axes.XLimMode),"auto");
        end
        function independentViewsAndNewGeometryResetTheComparisonDomain(test)
            frame=spatialFrame();
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.setScaleMode("expand");plot.update(frame,drawMode="none");
            shifted=frame;shifted.Data.Samples.Values=frame.Data.Samples.Values+100;
            plot.update(shifted,drawMode="none");axes=findall(plot.Figure,'Type','axes');
            test.verifyGreaterThan(axes.CLim(2),100);
            other=frame;other.ViewId="otherPhysicalVariable";
            plot.update(other,drawMode="none");test.verifyLessThan(axes.CLim(2),10);
            plot.update(shifted,drawMode="none");test.verifyGreaterThan(axes.CLim(2),100);
            other.GeometryId=string(repmat('a',1,64));plot.update(other,drawMode="none");
            axes=findall(plot.Figure,'Type','axes');test.verifyLessThan(axes.CLim(2),10);
            test.verifyEqual(plot.ScaleMode,"expand");
        end
        function switchingBackToAutoRestoresCurrentNativeColorRange(test)
            frame=spatialFrame();
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.setScaleMode("expand");plot.update(frame,drawMode="none");
            axes=findall(plot.Figure,'Type','axes');initial=axes.CLim;
            frame.Data.Samples.Values=.1*frame.Data.Samples.Values;
            plot.update(frame,drawMode="none");test.verifyEqual(axes.CLim,initial);
            plot.setScaleMode("auto");test.verifyEqual(axes.CLim,.1*initial,'AbsTol',1e-14);
            test.verifyEqual(plot.ScaleMode,"auto");
            plot.setScaleMode("expand");test.verifyEqual(axes.CLim,.1*initial,'AbsTol',1e-14);
        end
    end
end
function frame=spatialFrame()
% A complete tensor sample avoids any PDE/FE implementation in this display test.
grid=mdemat.data.mesh.Grid({[0,.5,1],[0,.5,1]});[x,y]=ndgrid(grid.Vertices{:});
result=mdemat.common.execution.exampleResult("parabolic","scale","structured", ...
    solution=struct('Grid',grid,'Location',["node","node"],'Periodic',[false,false], ...
    'Values',x(:)+2*y(:),'Time',0));
presentation=mdemat.application.experiment.resultPresentation(result);
view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
frame=mdemat.application.experiment.resultFrame(result,view);
end
function [frame,result,view]=trajectoryFrame()
result=mdemat.common.execution.exampleResult("ode","scale","notApplicable", ...
    report=struct('History',struct('time',[0,1],'value',[0,1])));
view=struct('Id',"history:value",'Kind',"history",'Path',{{'Report','History'}},'SpacePath',{{}}, ...
    'Field',"",'Component',1,'Index',1,'X',"time",'Y',"value",'Title',"true values",'Note',"");
frame=mdemat.application.experiment.resultFrame(result,view);
end
