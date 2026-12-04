classdef TestRealtimeRendering < matlab.unittest.TestCase
    % Repeated frames update owned scalar fields while static geometry lives.
    methods (Test)
        function tensorFramesReuseSurfacesColorbarsAndPhysicalMesh(test)
            [session,data]=makeSession("tensor");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            session.render(data,time=0);ax=session.Axes.fields{1};
            image=findall(ax,'Type','surface');mesh=findall(ax,'Tag','MdeMatMesh');
            bars=findall(session.getFigure('fields'),'Type','colorbar');
            test.verifyNumElements(image,1);test.verifyNumElements(mesh,1);
            test.verifyGreaterThanOrEqual(ax.XLim(2),1);
            data.NUMERIC.Data.U.Values=[4,3,2,1];
            session.render(data,time=.5);
            test.verifySameHandle(findall(ax,'Type','surface'),image);
            test.verifySameHandle(findall(ax,'Tag','MdeMatMesh'),mesh);
            test.verifySameHandle(findall(session.getFigure('fields'),'Type','colorbar'),bars);
            test.verifyEqual(image.CData,[4,2;3,1]);
            test.verifyTrue(contains(string(ax.Parent.Title.String),'0.5'));
        end
        function disconnectedTriangleTracesRemainDistinct(test)
            [session,data]=makeSession("triangles");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            session.render(data);ax=session.Axes.fields{1};image=findall(ax,'Type','patch');
            vertices=image.Vertices;faces=image.Faces;
            data.NUMERIC.Data.U.Values=[1,1,1,9,9,9];session.render(data);
            test.verifySameHandle(findall(ax,'Type','patch'),image);
            test.verifyEqual(image.Vertices,vertices);test.verifyEqual(image.Faces,faces);
            test.verifyEqual(image.FaceVertexCData,[1;1;1;9;9;9]);
        end
        function closedRectangularDiagonalKeepsBilinearValuesAndDgBreaks(test)
            panel=struct('Mode','slice1d','Field','U','ComponentId',1,'DatasetIds',"EXACT");
            layout=struct('Name','fields','Size',[1,1],'Panels',panel);
            session=mdemat.utils.visual.Visualizer(layout,visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            % Independent cell traces at x=1; xy is reproduced bilinearly.
            coordinates=[0,1,1,0,1,2,2,1;0,0,2,2,0,0,2,2];
            v=coordinates(1,:).*coordinates(2,:)+[zeros(1,4),10*ones(1,4)];
            sample=mdemat.data.sample.fieldSamples(v,coordinates=coordinates,connectivity=[1,2,3,4;5,6,7,8]);
            data.EXACT=struct('Type','exact','Data',struct('U',sample));
            session.render(data);ax=session.Axes.fields{1};line=findall(ax,'Type','line');
            test.verifyNumElements(line,1);finite=isfinite(line.XData);
            t=line.XData(finite)/sqrt(8)+.5;
            split=find(isnan(line.XData),1);
            expected=4*t.^2;expected(find(finite)>split)=expected(find(finite)>split)+10;
            test.verifyEqual(line.YData(finite),expected,AbsTol=2e-13);
            % At the common diagonal crossing both cell values survive.
            ids=find(abs(line.XData)<2e-14);
            test.verifyEqual(sort(line.YData(ids)),[1,11],AbsTol=2e-13);
            before=line.YData;data.EXACT.Data.U.Values=2*v;session.render(data);
            test.verifySameHandle(findall(ax,'Type','line'),line);
            test.verifyEqual(line.YData(finite),2*before(finite),AbsTol=3e-13);
            test.verifyEqual(line.XData(find(finite,1)), -sqrt(8)/2,AbsTol=2e-14);
            test.verifyEqual(line.XData(find(finite,1,'last')),sqrt(8)/2,AbsTol=2e-14);
        end

        function triangularDiagonalPreservesDisconnectedDomains(test)
            panel=struct('Mode','slice1d','Field','U','ComponentId',1,'DatasetIds',"EXACT");
            session=mdemat.utils.visual.Visualizer(struct('Name','fields','Size',[1,1],'Panels',panel),visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            coordinates=[0,1,0,2,3,3;0,0,1,2,2,3];
            sample=mdemat.data.sample.fieldSamples(sum(coordinates,1),coordinates=coordinates,connectivity=[1,2,3;4,5,6]);
            data.EXACT=struct('Type','exact','Data',struct('U',sample));
            session.render(data);line=findall(session.Axes.fields{1},'Type','line');
            finite=isfinite(line.XData);t=line.XData(finite)/sqrt(18)+.5;
            test.verifyEqual(line.YData(finite),6*t,AbsTol=4e-13);
            test.verifyTrue(any(isnan(line.XData)));
            % No sampled segment crosses the actual gap between triangles.
            test.verifyFalse(any(t>1/6+1e-13&t<2/3-1e-13));
        end
        function geometryChangeAndMissingArtistsRebuildSafely(test)
            [session,data]=makeSession("tensor");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            session.render(data);ax=session.Axes.fields{1};old=findall(ax,'Type','surface');
            data.NUMERIC.Data.U.Axes={[0,2],[0,1]};session.render(data);
            test.verifyFalse(isgraphics(old));image=findall(ax,'Type','surface');
            delete(image);session.render(data);
            test.verifyNumElements(findall(ax,'Type','surface'),1);
            before=findall(ax,'Type','surface');bad=data;bad.NUMERIC.Data.U.Mesh.Edges=[1,99];
            test.verifyError(@()session.render(bad),'mdemat:tools:visual:InvalidMesh');
            test.verifyTrue(isgraphics(before));test.verifyFalse(session.InRender);
        end
        function zeroPaddingKeepsExtremeConstantColorLimitsRepresentable(test)
            [session,data]=makeSession("tensor");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            session.setStyle(mdemat.utils.visual.plotStyle(colorPadding=0));
            image=[];
            for value=[1e308,-1e308,realmax,-realmax,0]
                data.NUMERIC.Data.U.Values=repmat(value,1,4);
                session.render(data);
                axes=session.Axes.fields{1};limits=axes.CLim;
                test.verifyTrue(all(isfinite(limits)));
                test.verifyLessThan(limits(1),limits(2));
                test.verifyLessThanOrEqual(limits(1),value);
                test.verifyGreaterThanOrEqual(limits(2),value);
                actual=findall(axes,'Type','surface');
                if isempty(image),image=actual;else,test.verifySameHandle(actual,image);end
                test.verifyEqual(image.CData,repmat(value,2,2));
            end
        end

        function threeDimensionalPointsKeepTheirSpatialViewAndMesh(test)
            panel=struct('Mode','points','Field','U','ComponentId',1, ...
                'DatasetIds',"NUMERIC",'Label',"density_component");
            session=mdemat.utils.visual.Visualizer(struct('Name','fields','Size',[1,1],'Panels',panel),visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            coordinates=[0,1,0,0;0,0,1,0;0,0,0,1];
            edges=[1,2;1,3;1,4;2,3;2,4;3,4];
            viewData=mdemat.data.sample.fieldSamples(1:4,coordinates=coordinates);
            viewData.Mesh=struct('Coordinates',coordinates,'Edges',edges);
            data.NUMERIC=struct('Type','numeric','Data',struct('U',viewData));
            session.render(data);axes=session.Axes.fields{1};
            cloud=findall(axes,'Type','scatter');mesh=findall(axes,'Tag','MdeMatMesh');
            test.verifyNumElements(cloud,1);test.verifyNumElements(mesh,1);
            test.verifyEqual(axes.View,[-37.5,30],AbsTol=eps);
            test.verifyEqual(axes.DataAspectRatio,[1,1,1]);
            test.verifyEqual(string(axes.XLabel.String),"x");
            test.verifyEqual(string(axes.YLabel.String),"y");
            test.verifyEqual(string(axes.ZLabel.String),"z");
            bar=findall(session.getFigure('fields'),'Type','colorbar');
            test.verifyNumElements(bar,1);
            test.verifyEqual(string(bar.Label.String),"density_component");
            test.verifyEqual(bar.Label.Interpreter,'none');
            test.verifyEqual(cloud.ZData(:),coordinates(3,:).');
            finiteZ=mesh.ZData(isfinite(mesh.ZData));
            test.verifyEqual([min(finiteZ),max(finiteZ)],[0,1]);
            expectedZ=[reshape(coordinates(3,edges.'),2,[]);nan(1,size(edges,1))];
            test.verifyEqual(mesh.ZData(:),expectedZ(:));
            view(axes,45,20);data.NUMERIC.Data.U.Values=2:2:8;
            session.render(data);
            test.verifySameHandle(findall(axes,'Type','scatter'),cloud);
            test.verifySameHandle(findall(axes,'Tag','MdeMatMesh'),mesh);
            test.verifyEqual(cloud.CData(:),(2:2:8).');
            test.verifyEqual(axes.View,[45,20],AbsTol=eps);
            test.verifyEqual(mesh.ZData(:),expectedZ(:));
        end

        function oneDimensionalLegendAndLineAreUpdatedInPlace(test)
            panel=struct('Mode','1d','Field','U','ComponentId',1,'DatasetIds',"EXACT");
            session=mdemat.utils.visual.Visualizer(struct('Name','fields','Size',[1,1],'Panels',panel),visible="off");
            cleanup=onCleanup(@()session.finalize(force=true)); %#ok<NASGU>
            data.EXACT=struct('Type','exact','Data',struct('U',mdemat.data.sample.fieldSamples([0,1],axes={[0,1]})));
            session.render(data);ax=session.Axes.fields{1};line=findall(ax,'Type','line');legend=ax.Legend;
            data.EXACT.Data.U.Values=[2,4];session.render(data);
            test.verifySameHandle(findall(ax,'Type','line'),line);test.verifySameHandle(ax.Legend,legend);
            test.verifyEqual(line.YData(:),[2;4]);
        end
    end
end
function [session,data]=makeSession(kind)
panel=struct('Mode','2d','Field','U','ComponentId',1,'DatasetIds',"NUMERIC");
session=mdemat.utils.visual.Visualizer(struct('Name','fields','Size',[1,1],'Panels',panel),visible="off");
if kind=="tensor"
    view=mdemat.data.sample.fieldSamples([0,1,2,3],axes={[.1,.9],[.1,.9]});
else
    view=mdemat.data.sample.fieldSamples(1:6,coordinates=[0,1,0,1,1,0;0,0,1,0,1,1],connectivity=[1,2,3;4,5,6]);
end
view.Mesh=struct('Coordinates',[0,1,0,1;0,0,1,1],'Edges',[1,2;2,4;4,3;3,1]);
data.NUMERIC=struct('Type','numeric','Data',struct('U',view));
end
