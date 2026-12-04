classdef TestPlotStyleParity < matlab.unittest.TestCase
    % Actual command-line producers and GUI graphs share native properties.
    properties (TestParameter)
        Degree={1,2}
    end
    methods (Test)
        function aRealTwoDimensionalExampleUsesTheSameDefaultStyle(test,Degree)
            prepare(test);
            result=anisotropicEllipticExample(method="h1",resolution=2,degree=Degree,plot=true);
            cli=result.Visualization.Axes.H1{1};
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="fem"&[presentation.Views.Field]=="U",1));
            output=mdemat.application.experiment.plotResultView(result,descriptor,visible="off");
            test.addTeardown(@()delete(output.Owner));
            gui=findall(output.Figures,'Type','axes');test.assertNumElements(gui,1);
            compareAxes(test,cli,gui);
            test.verifyEqual(colormap(gui),colormap(cli));
            actual=findall(gui,'Type','patch');expected=findall(cli,'Type','patch');
            test.assertNumElements(actual,1);test.assertNumElements(expected,1);
            test.verifyEqual(actual.FaceVertexCData,expected.FaceVertexCData);
            test.verifyEqual(actual.FaceColor,expected.FaceColor);test.verifyEqual(actual.EdgeColor,expected.EdgeColor);
        end
        function aRealNodalExampleKeepsTheSameNumericMarkers(test)
            prepare(test);
            result=heatExample(resolution=8,finalTime=.002,dt=.001,plot=true);
            cli=result.Visualization.Axes.solution{1};
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
            output=mdemat.application.experiment.plotResultView(result,descriptor,visible="off");
            test.addTeardown(@()delete(output.Owner));gui=findall(output.Figures,'Type','axes');
            compareAxes(test,cli,gui);
            compareCurve(test,fieldArtist(cli),fieldArtist(gui));
        end
        function actualOdeHistoryAndFinalGraphsHaveTheSameMethodStyle(test)
            prepare(test);
            result=protheroRobinsonExample(methods="Bdf2",plot=true, ...
                finalTime=.02,implicitStep=.01);
            figures=result.Visualization;
            selected=figures(arrayfun(@(f)string(f.Name)=="Prothero-Robinson Solution",figures));
            test.assertNumElements(selected,1);cli=findall(selected,'Type','axes');
            traces=findall(cli,'Type','line');
            native=traces(arrayfun(@(h)startsWith(lower(string(h.DisplayName)),"bdf2"),traces));
            test.assertNumElements(native,1);
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="trajectory",1));
            output=mdemat.application.experiment.plotResultView(result,descriptor,visible="off");
            test.addTeardown(@()delete(output.Owner));gui=findall(output.Figures,'Type','axes');
            compareAxes(test,cli,gui);compareCurve(test,native,fieldArtist(gui));
            reference=findall(gui,'Tag','MdeMatReference');test.assertNumElements(reference,1);
            test.verifyEqual(reference.XData(:),result.Details.times{1}(:));
            test.verifyEqual(reference.YData(:),exp(-result.Details.times{1}(:)));
            test.verifyEqual(reference.Color,[0,0,0]);test.verifyEqual(reference.LineWidth,3);
            live=figures(arrayfun(@(f)contains(string(f.Name),"接受态轨迹"),figures));
            test.assertNumElements(live,1);liveAxes=findall(live,'Type','axes');
            compareCurve(test,native,fieldArtist(liveAxes));compareAxes(test,cli,liveAxes);
        end
        function explicitDisplayCountsKeepIndependentClosedTraces(test)
            mesh=mdemat.data.mesh.Grid({[0,.3,1],[-1,0,2]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.orthotopeExpansion(2,1));
            counts=[3,5];scheme=mdemat.custom.execution.Scheme();
            [plan,~]=scheme.plotSampling(space,counts);
            expected=mdemat.common.fem.interiorSamplingPlan(space,counts,closedCells=true);
            test.verifyEqual(plan.Coordinates,expected.Coordinates);
            test.verifyEqual(plan.Connectivity,expected.Connectivity);
            coefficients=space.fit(@(x)1+x(1,:)-2*x(2,:));
            result=mdemat.common.execution.exampleResult("elliptic","display","structured", ...
                solution=struct('Space',space,'U',coefficients),details=struct('DisplayResolution',counts));
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="fem",1));
            frame=mdemat.application.experiment.resultFrame(result,descriptor);
            test.verifyEqual(frame.Data.Samples.Coordinates,expected.Coordinates);
            test.verifyEqual(frame.Data.Samples.Values,1+expected.Coordinates(1,:)-2*expected.Coordinates(2,:), ...
                'AbsTol',4e-13);
            test.verifyEqual(size(frame.Data.Samples.Coordinates,2),space.NMeshElements*prod(counts));
            % A one-dimensional legacy Grid now includes both cell endpoints,
            % with two independent values at every interior DG interface.
            lineSpace=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.3,1]}), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            linePlan=scheme.plotSampling(lineSpace,4);
            test.verifyEqual(linePlan.Coordinates(1,[1,4,5,8]),[0,.3,.3,1],'AbsTol',2e-16);
            test.verifyEqual(mdemat.utils.visual.samplingResolution([0,1,5]),[4,4,7]);
        end
        function actualRadiationDensityUsesTheSameClosedCellsAndColorLimits(test)
            prepare(test);
            result=gaussianRadiationExample(plot=true,resolution=[2,2],finalTime=.001, ...
                dt=.001,cfl=[],verbosity=0,reference=false,numeric=true,orders=2,velocityPairs=[0,4]);
            cli=findall(result.Visualization,'Type','patch','Tag','MdeMatRadiationDensity');
            test.assertNumElements(cli,1);cliAxes=ancestor(cli,'axes');
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views([presentation.Views.Kind]=="kinetic"&[presentation.Views.Field]=="Density");
            test.assertNumElements(view,1);
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.addTeardown(@()delete(output.Owner));gui=findall(output.Figures,'Type','axes');
            compareAxes(test,cliAxes,gui);test.verifyEqual(colormap(gui),colormap(cliAxes));
            test.verifyEqual(gui.CLim,cliAxes.CLim);
            patch=findall(gui,'Type','patch');test.assertNumElements(patch,1);
            test.verifyEqual(patch.Vertices,cli.Vertices);test.verifyEqual(patch.Faces,cli.Faces);
            test.verifyEqual(patch.FaceVertexCData,cli.FaceVertexCData,'AbsTol',4e-14);
            test.verifyEqual(patch.FaceColor,cli.FaceColor);test.verifyEqual(patch.EdgeColor,cli.EdgeColor);
            test.verifyEqual(result.Details.DisplayResolution,mdemat.utils.visual.samplingResolution(1));
        end
        function styleOverridesAndNamedKeysDoNotTouchCallerDefaults(test)
            before=get(groot,'DefaultAxesFontSize');figure=mdemat.utils.visual.createFigure(visible="off");
            test.addTeardown(@()delete(figure));ax=axes('Parent',figure);ax.XScale='log';view(ax,23,41);
            camera=ax.View;current=get(groot,'CurrentFigure');
            style=mdemat.utils.visual.plotStyle(discreteColorScheme="muted",continuousColorScheme="burd", ...
                fontSize=11,axisLabelFontSize=13,titleFontSize=14,legendFontSize=12,lineWidth=3);
            mdemat.utils.visual.applyAxesStyle(ax,style);
            test.verifyEqual(ax.FontSize,11);test.verifyEqual(ax.XLabel.FontSize,13);test.verifyEqual(ax.Title.FontSize,14);
            test.verifyEqual(ax.TitleFontSizeMultiplier,14/11);
            test.verifyEqual(ax.LabelFontSizeMultiplier,13/11);
            % An empty title must keep the shared style after the legacy
            % caller resets the axes font or supplies its title afterwards.
            ax.FontSize=11;title(ax,'Accepted solution');xlabel(ax,'position');
            test.verifyEqual(ax.Title.FontSize,14);test.verifyEqual(ax.XLabel.FontSize,13);
            test.verifyEqual(ax.XScale,'log');test.verifyEqual(ax.View,camera);
            test.verifyEqual(get(groot,'DefaultAxesFontSize'),before);test.verifyEqual(get(groot,'CurrentFigure'),current);
            first=mdemat.utils.visual.curveStyle(style,1,key="bdf2");
            subset=mdemat.utils.visual.curveStyle(style,7,key="bdf2");
            test.verifyEqual(first,subset);test.verifyEqual(first.LineWidth,3);
            test.verifyEqual(mdemat.utils.visual.curveStyle(style).Color,style.Palette{1});
        end
    end
end

function prepare(test)
before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
previous=path;test.addTeardown(@()path(previous));root=mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples'),fullfile(root,'examples','elliptic'), ...
    fullfile(root,'examples','parabolic'),fullfile(root,'examples','ode'), ...
    fullfile(root,'examples','radiation'));
visible=get(groot,'DefaultFigureVisible');test.addTeardown(@()set(groot,'DefaultFigureVisible',visible));
set(groot,'DefaultFigureVisible','off');
end
function compareAxes(test,expected,actual)
for key=["FontSize","XGrid","YGrid","Box"]
    test.verifyEqual(actual.(key),expected.(key));
end
test.verifyEqual(actual.XLabel.FontSize,expected.XLabel.FontSize);
test.verifyEqual(actual.YLabel.FontSize,expected.YLabel.FontSize);
test.verifyEqual(actual.Title.FontSize,expected.Title.FontSize);
end
function compareCurve(test,expected,actual)
test.assertNumElements(expected,1);test.assertNumElements(actual,1);
for key=["Color","LineStyle","Marker","LineWidth"]
    test.verifyEqual(actual.(key),expected.(key));
end
test.verifyEqual(actual.XData,expected.XData);test.verifyEqual(actual.YData,expected.YData);
end
function artist=fieldArtist(axes)
artist=findall(axes,'Type','line');
artist=artist(~arrayfun(@(h)ismember(string(h.Tag),["MdeMatMesh","MdeMatReference"])|| ...
    ismember(string(h.DisplayName),["REF","Exact"]),artist));
end
function closeNewFigures(before)
figures=findall(groot,'Type','figure');delete(setdiff(figures,before));
end
