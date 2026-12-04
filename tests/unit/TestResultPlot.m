classdef TestResultPlot < matlab.unittest.TestCase
    properties (TestParameter)
        meshType = {"structured","unstructured"}
        location = {["node","node"],["node","cellcenter"]}
    end
    methods (Test)
        function retainedAndLivePlotsUseTheSameFieldGraphics(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            [result,view]=finiteElementResult("unstructured");
            frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000);
            live=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(live));
            live.update(frame,drawMode="flush");
            retained=mdemat.application.experiment.plotResultView(result,view,visible="off",maxPoints=2000);
            test.addTeardown(@()delete(retained.Owner));
            a=fieldArtists(live.Figure);b=fieldArtists(retained.Figures);
            test.verifyEqual(a.Vertices,b.Vertices);test.verifyEqual(a.Faces,b.Faces);
            test.verifyEqual(a.FaceVertexCData,b.FaceVertexCData);test.verifyEqual(live.Points,retained.Points);
            test.verifyNotEqual(live.Figure,retained.Figures);
        end
        function cameraAndSurfaceChangesPreserveThePhysicalSamples(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            [result,view]=finiteElementResult("structured");
            frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");figure=plot.Figure;artist=fieldArtists(figure);
            original=artist.Vertices;colors=artist.FaceVertexCData;mesh=findall(figure,'Tag','MdeMatMesh');
            plot.setView("surface");test.verifyEqual(artist.Vertices(:,1:2),original(:,1:2));
            test.verifyEqual(artist.Vertices(:,3),frame.Data.Samples.Values(:));
            test.verifyEqual(artist.FaceVertexCData,colors);
            result.Solution.U=result.Solution.U+1;
            next=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000,previous=frame);
            plot.update(next,drawMode="flush");
            test.verifyEqual(plot.Figure,figure);test.verifyEqual(fieldArtists(figure),artist);
            test.verifyEqual(artist.Vertices(:,3),next.Data.Samples.Values(:));
            for direction=["xy","xz","yz","auto"]
                plot.setView(direction);
                test.verifyEqual(artist.Vertices(:,1:2),original(:,1:2));
                test.verifyEqual(artist.FaceVertexCData,next.Data.Samples.Values(:));
                test.verifyEqual(findall(figure,'Tag','MdeMatMesh'),mesh);
            end
            test.verifyEqual(artist.Vertices(:,3),zeros(size(colors)));
            test.verifyEqual(plot.Statistics.GeometryBuilds,1);
            test.verifyEqual(frame.Data.Samples.Coordinates,original(:,1:2).');
        end
        function threeDimensionalCameraNeverReplacesPhysicalZByTheSolution(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            mesh=mdemat.data.mesh.Grid.uniform([0,1,0,1,0,1],[1,1,1]);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("hexahedron",1,conformity="L2"));
            result=mdemat.common.execution.exampleResult("parabolic","spatial","structured", ...
                solution=struct('Space',space,'U',space.fit(@(X)10+X(1,:)+2*X(2,:)+3*X(3,:))));
            presentation=mdemat.application.experiment.resultPresentation(result);view=presentation.Views(1);
            frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");artist=findall(plot.Figure,'Type','scatter');
            test.assertNumElements(artist,1);xyz=[artist.XData(:),artist.YData(:),artist.ZData(:)];colors=artist.CData;
            for direction=["surface","xy","xz","yz","auto"]
                plot.setView(direction);
                test.verifyEqual([artist.XData(:),artist.YData(:),artist.ZData(:)],xyz);
                test.verifyEqual(artist.CData,colors);
            end
            test.verifyEqual(xyz,frame.Data.Samples.Coordinates.');test.verifyEqual(plot.Statistics.GeometryBuilds,1);
        end
        function constructorIsLazyAndNeverOwnsCallerFigures(test)
            before=findall(groot,'Type','figure');
            plot=mdemat.application.experiment.ResultPlot(visible="off");
            test.addTeardown(@()delete(plot));
            test.verifyEmpty(plot.Figures);test.verifyEqual(plot.Points,0);
            test.verifyEqual(findall(groot,'Type','figure'),before);
        end
        function repeatedScalarFieldsReuseAllGeometryAndActualArtists(test,meshType)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            [result,view]=finiteElementResult(meshType);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            first=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000,sequence=1);
            plot.update(first,drawMode="flush");figure=plot.Figure;
            artists=fieldArtists(figure);test.verifyNumElements(artists,1);
            mesh=findall(figure,'Tag','MdeMatMesh');test.verifyNumElements(mesh,1);
            colorbar=findall(figure,'Type','colorbar');test.verifyNumElements(colorbar,1);
            count=numel(findall(figure));last=first;
            for index=1:8
                result.Solution.U=result.Solution.U+.125;
                result.Solution.Time=index/8;
                last=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000,sequence=index+1);
                test.verifyEqual(last.GeometryId,first.GeometryId);
                plot.update(last,drawMode="flush");
                test.verifyEqual(plot.Figure,figure);test.verifyEqual(fieldArtists(figure),artists);
                test.verifyEqual(findall(figure,'Tag','MdeMatMesh'),mesh);
                test.verifyEqual(findall(figure,'Type','colorbar'),colorbar);
                test.verifyEqual(numel(findall(figure)),count);
            end
            if isgraphics(artists,'patch'),actual=artists.FaceVertexCData;else,actual=artists.CData;end
            test.verifyEqual(actual(:),last.Data.Samples.Values(:));
            test.verifyEqual(plot.Statistics.GeometryBuilds,1);test.verifyEqual(plot.Statistics.ValueUpdates,8);
            test.verifyEqual(plot.Points,numel(last.Data.Samples.Values));
            points=last.Data.Samples.Mesh.Coordinates;
            test.verifyEqual(min(points,[],2),[0;0]);test.verifyEqual(max(points,[],2),[1;1]);
            test.verifyEqual(min(mesh.XData),0);test.verifyEqual(max(mesh.XData),1);
            test.verifyEqual(min(mesh.YData),0);test.verifyEqual(max(mesh.YData),1);
        end
        function nodalTensorFieldsKeepTheirActualAxesAndComponent(test,location)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[4,3]);axes=grid.Vertices;
            axes{1}=axes{1}(1:end-1);
            if location(2)=="cellcenter",centers=grid.Centroids;axes{2}=centers{2};end
            [x,y]=ndgrid(axes{:});values=[x(:)+2*y(:),10+x(:)-y(:)];
            result=mdemat.common.execution.exampleResult("parabolic","tensor","structured", ...
                solution=struct('Grid',grid,'Location',location,'Periodic',[true,false],'Values',values));
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views(find([presentation.Views.Kind]=="fdm"&[presentation.Views.Component]==2,1));
            frame=mdemat.application.experiment.resultFrame(result,view);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");artist=findall(plot.Figure,'Type','surface');
            test.assertNumElements(artist,1);expected=reshape(values(:,2),size(x));expected=[expected;expected(1,:)];
            test.verifyEqual(artist.CData,expected);
            [actualX,actualY]=ndgrid(frame.Data.Samples.Axes{:});
            test.verifyEqual(artist.XData,actualX);test.verifyEqual(artist.YData,actualY);
            result.Solution.Values(:,2)=result.Solution.Values(:,2)+3;
            next=mdemat.application.experiment.resultFrame(result,view,previous=frame);
            plot.update(next,drawMode="flush");test.verifyEqual(findall(plot.Figure,'Type','surface'),artist);
            test.verifyEqual(artist.CData,expected+3);test.verifyEqual(result.Solution.Values(:,1),values(:,1));
            mesh=findall(plot.Figure,'Tag','MdeMatMesh');
            test.verifyEqual([min(mesh.XData),max(mesh.XData),min(mesh.YData),max(mesh.YData)],[0,1,0,1]);
        end
        function oneDimensionalDgTracesRemainDisconnected(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
            result=mdemat.common.execution.exampleResult("hyperbolic","traces","structured", ...
                solution=struct('Space',space,'U',[1;1;3;3],'Time',.2));
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views(find([presentation.Views.Kind]=="fem",1));
            frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=100);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");
            lines=findall(plot.Figure,'Type','line');lines=lines(arrayfun(@(h)string(h.Tag)~="MdeMatMesh",lines));
            test.verifyNumElements(lines,1);x=lines.XData;y=lines.YData;
            test.verifyEqual(nnz(isnan(x)),size(frame.Data.Samples.Connectivity,1));
            atInterface=x==.5;test.verifyEqual(sort(unique(y(atInterface))),[1,3]);
            boundaries=find(isnan(x));start=1;
            for stop=boundaries(:).'
                finite=y(start:stop-1);test.verifyLessThanOrEqual(max(finite)-min(finite),1e-14);start=stop+1;
            end
            result.Solution.U=result.Solution.U+2;
            next=mdemat.application.experiment.resultFrame(result,view,maxPoints=100,sequence=1);
            plot.update(next,drawMode="flush");
            current=findall(plot.Figure,'Type','line');current=current(arrayfun(@(h)string(h.Tag)~="MdeMatMesh",current));
            test.verifyEqual(current,lines);
            test.verifyEqual(sort(unique(lines.YData(atInterface))),[3,5]);
        end
        function curvesKeepMissingGapsAndUpdateCoordinatesInPlace(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            result=mdemat.common.execution.exampleResult("ode","diagnostic","notApplicable", ...
                report=struct('History',struct('time',[0,1,2,3],'energy',[1,NaN,3,4])));
            view=historyView();frame=mdemat.application.experiment.resultFrame(result,view);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");artist=findall(plot.Figure,'Type','line');
            test.verifyNumElements(artist,1);test.verifyTrue(isnan(artist.XData(2)));test.verifyTrue(isnan(artist.YData(2)));
            result.Report.History=struct('time',[0,1,2,3,4],'energy',[2,3,NaN,5,6]);
            frame=mdemat.application.experiment.resultFrame(result,view,sequence=1);
            plot.update(frame,drawMode="flush");test.verifyEqual(findall(plot.Figure,'Type','line'),artist);
            test.verifyEqual(artist.YData([1,2,4,5]),[2,3,5,6]);test.verifyTrue(isnan(artist.YData(3)));
            test.verifyEqual(plot.Statistics.GeometryBuilds,1);
        end
        function geometryCacheRetainsExactCoordinatesRatherThanOnlyTheirShape(test)
            [result,view]=finiteElementResult("structured");
            first=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000);
            result.Solution.U=result.Solution.U+.25;
            next=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000,previous=first);
            test.verifyEqual(next.GeometryId,first.GeometryId);test.verifyTrue(next.Timings.GeometryReused);
            altered=first;altered.Data.Samples.Coordinates(1,1)=.01;
            changed=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000,previous=altered);
            test.verifyEqual(changed.GeometryId,first.GeometryId);test.verifyFalse(changed.Timings.GeometryReused);
        end
        function sameSizeChangedCoordinatesRequireNewGeometry(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            result=mdemat.common.execution.exampleResult("parabolic","profile","structured", ...
                solution=struct('Grid',mdemat.data.mesh.Grid({[0,.25,.5,.75,1]}),'Values',[0;1;2;3;4]));
            presentation=mdemat.application.experiment.resultPresentation(result);view=presentation.Views(1);
            first=mdemat.application.experiment.resultFrame(result,view);
            result.Solution.Grid=mdemat.data.mesh.Grid({[0,.1,.4,.8,1]});
            second=mdemat.application.experiment.resultFrame(result,view);
            test.verifyNotEqual(first.GeometryId,second.GeometryId);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(first,drawMode="flush");old=plot.Figure;plot.update(second,drawMode="flush");
            test.verifyFalse(isgraphics(old));test.verifyEqual(plot.Statistics.GeometryBuilds,2);
            test.verifyNumElements(setdiff(findall(groot,'Type','figure'),before),1);
        end
        function closedWindowCanBeRecreatedWithoutTouchingCallerFigure(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            caller=mdemat.utils.visual.createFigure(visible="off");set(groot,'CurrentFigure',caller);
            [result,view]=finiteElementResult("structured");frame=mdemat.application.experiment.resultFrame(result,view);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");first=plot.Figure;plot.close();plot.close();
            test.verifyFalse(isgraphics(first));test.verifyTrue(isgraphics(caller));
            plot.update(frame,drawMode="flush");test.verifyTrue(isgraphics(plot.Figure));
            test.verifyEqual(get(groot,'CurrentFigure'),caller);test.verifyEqual(plot.Statistics.GeometryBuilds,2);
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(string(temp.Folder),'native-result.png');plot.export(file);test.verifyTrue(isfile(file));
            plot.close();plot.show();test.verifyEqual(string(plot.Figure.Visible),"on");
            changed=frame;changed.GeometryId=string(repmat('b',1,64));
            plot.update(changed,drawMode="flush");test.verifyEqual(string(plot.Figure.Visible),"on");
        end
        function malformedValuesOrGeometryPreserveTheAcceptedPlot(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            [result,view]=finiteElementResult("structured");frame=mdemat.application.experiment.resultFrame(result,view);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");figure=plot.Figure;artist=fieldArtists(figure);old=artist.FaceVertexCData;
            bad=frame;bad.Data.Samples.Values(1)=Inf;
            test.verifyError(@()plot.update(bad),'mdemat:tools:visual:InfiniteValues');
            test.verifyEqual(artist.FaceVertexCData,old);test.verifyEqual(plot.Statistics.Updates,1);
            bad=frame;bad.Data.Samples.Coordinates(1,1)=NaN;bad.GeometryId=string(repmat('a',1,64));
            test.verifyError(@()plot.update(bad),'mdemat:tools:visual:InvalidCoordinates');
            test.verifyEqual(plot.Figure,figure);test.verifyEqual(artist.FaceVertexCData,old);
            bad=frame;bad.Data.Samples.Mesh.Coordinates(1,1)=.01;
            test.verifyError(@()plot.update(bad),'mdemat:experiment:FrameGeometry');
            test.verifyEqual(plot.Figure,figure);
        end
        function aTruncatedTensorCurveCannotOverwriteTheAcceptedValues(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            result=mdemat.common.execution.exampleResult("parabolic","line","structured", ...
                solution=struct('Grid',mdemat.data.mesh.Grid({[0,.1,.4,.8,1]}),'Values',[1;2;3;4;5]));
            presentation=mdemat.application.experiment.resultPresentation(result);
            frame=mdemat.application.experiment.resultFrame(result,presentation.Views(1));
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");
            artist=findall(plot.Figure,'Type','line');artist=artist(arrayfun(@(h)string(h.Tag)~="MdeMatMesh",artist));
            oldX=artist.XData;oldY=artist.YData;
            invalid=frame;invalid.Data.Samples.Values=invalid.Data.Samples.Values(1:end-1);
            test.verifyError(@()plot.update(invalid),'mdemat:experiment:FrameValues');
            test.verifyEqual(artist.XData,oldX);test.verifyEqual(artist.YData,oldY);
            test.verifyEqual(plot.Statistics.Updates,1);
        end
        function constantAndMissingFieldColorsRemainFinite(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            [result,view]=finiteElementResult("structured");result.Solution.U(:)=2;
            frame=mdemat.application.experiment.resultFrame(result,view);
            plot=mdemat.application.experiment.ResultPlot(visible="off");test.addTeardown(@()delete(plot));
            plot.update(frame,drawMode="flush");axes=findall(plot.Figure,'Type','axes');bounds=axes.CLim;
            test.verifyTrue(all(isfinite(bounds)));test.verifyLessThan(bounds(1),2);test.verifyGreaterThan(bounds(2),2);
            frame.Data.Samples.Values(:)=NaN;plot.update(frame,drawMode="flush");
            artist=fieldArtists(plot.Figure);test.verifyTrue(all(isnan(artist.FaceVertexCData)));
            test.verifyEqual(axes.CLim,bounds);
        end
        function frameContainsNoLiveNumericalObjectsAndIsBudgeted(test)
            [result,view]=finiteElementResult("unstructured");before=result.Solution.U;
            frame=mdemat.application.experiment.resultFrame(result,view,maxPoints=2000);
            test.verifyTrue(mdemat.utils.base.isPlainValue(frame));test.verifyEqual(result.Solution.U,before);
            test.verifyEqual(strlength(frame.GeometryId),64);
            test.verifyError(@()mdemat.application.experiment.resultFrame(result,view,maxPoints=2), ...
                'mdemat:experiment:PlotBudget');
        end
    end
end
function [result,view]=finiteElementResult(type)
mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,3],type=type,seed=7);
cell="quadrilateral";if type=="unstructured",cell="triangle";end
space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(cell,1,conformity="L2"));
coefficients=space.fit(@(X)1+X(1,:)+2*X(2,:));
result=mdemat.common.execution.exampleResult("parabolic","field",type, ...
    solution=struct('Space',space,'U',coefficients,'Time',0));
presentation=mdemat.application.experiment.resultPresentation(result);view=presentation.Views(find([presentation.Views.Kind]=="fem",1));
end
function view=historyView()
view=struct('Id',"history",'Kind',"history",'Path',{{'Report','History'}},'SpacePath',{{}}, ...
    'Field',"",'Component',1,'Index',1,'X',"time",'Y',"energy",'Title',"actual diagnostic",'Note',"");
end
function artists=fieldArtists(figure)
artists=findall(figure,'Type','patch');if isempty(artists),artists=findall(figure,'Type','surface');end
end
function closeNewFigures(before)
figures=setdiff(findall(groot,'Type','figure'),before);delete(figures(isgraphics(figures)));
end
