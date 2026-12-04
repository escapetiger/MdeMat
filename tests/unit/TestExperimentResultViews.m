classdef TestExperimentResultViews < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    properties(TestParameter)
        meshType = {"structured","unstructured"}
        kineticEntry = {"beamRadiationExample","plasmaTimeStudy"}
        location = {["node","node"],["node","cellcenter"]}
    end
    methods(Test)
        function emptyAndTableOnlyResultsDoNotFabricateASolution(test)
            before=findall(groot,'Type','figure');
            empty=mdemat.application.experiment.resultPresentation([]);
            test.verifyEmpty(empty.Views);test.verifySubstring(empty.Summary,'No accepted result');
            tab=table([.5;.25;.125],[.25;.0625;.015625],'VariableNames',{'H','L2'});
            result=mdemat.common.execution.exampleResult("elliptic","space","structured", ...
                tables=struct('Accuracy',tab),report=struct('InitialMass',2,'FinalMass',2,'MassChange',0, ...
                'H1',struct('ResidualNorm',1e-12,'Converged',true),'LDG',struct('ResidualNorm',2e-12,'Converged',true)), ...
                manifest=struct('Files',{{'first.csv';'second.mat'}}), ...
                details=struct('Solver',struct('Method',"ldg",'Class',"actual.Method")));
            presentation=mdemat.application.experiment.resultPresentation(result);
            test.verifyTrue(all([presentation.Views.Kind]=="table"));
            test.verifySubstring(join(presentation.Summary,newline),'MassChange');
            test.verifySubstring(join(presentation.Summary,newline),'actual.Method');
            test.verifyEqual(size(presentation.Summary,2),1);
            for diagnostic=["InitialMass","FinalMass","H1 · ResidualNorm","H1 · Converged","LDG · ResidualNorm","LDG · Converged"]
                test.verifySubstring(join(presentation.Summary,newline),diagnostic);
            end
            test.verifyTrue(any(contains(presentation.Limitations,'rather than the full solution field')));
            test.verifyEqual(presentation.Artifacts,["first.csv";"second.mat"]);
            test.verifyEqual(findall(groot,'Type','figure'),before);
            test.verifyError(@()mdemat.application.experiment.resultPresentation([result,result]), ...
                'mdemat:experiment:ResultPresentation');
        end
        function finiteElementViewsRetainTheFieldAndMesh(test,meshType)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,3],type=meshType,seed=7);
            type="quadrilateral";if meshType=="unstructured",type="triangle";end
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,1,conformity="L2"));
            coefficients=space.fit(@(X)1+X(1,:)+2*X(2,:));
            solution=struct('Space',space,'U',coefficients,'Time',.25);
            result=mdemat.common.execution.exampleResult("parabolic","solution",meshType,solution=solution);
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views(find([presentation.Views.Kind]=="fem",1));
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.verifyNumElements(output.Figures,1);test.verifyGreaterThan(output.Points,0);
            test.verifyEqual(result.Solution.U,coefficients);
            test.verifyClass(output.Session,'mdemat.utils.visual.Visualizer');
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temp.Folder,'accepted-field.png');exportgraphics(output.Figures(1),file);
            test.verifyTrue(isfile(file));
            test.verifyNotEmpty(findall(output.Figures(1),'Type','patch'));
            test.verifyError(@()mdemat.application.experiment.plotResultView(result,view,visible="off",maxPoints=2), ...
                'mdemat:experiment:PlotBudget');
            test.verifyNumElements(setdiff(findall(groot,'Type','figure'),before),1);
        end
        function fieldDisplayBudgetRetainsEveryCellAndIndependentTrace(test,meshType)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            mesh=mdemat.common.geometry.boxMesh([0,1,0,1],[2,3],type=meshType,seed=7);
            type="quadrilateral";fullPerCell=9;minimumPerCell=4;
            if meshType=="unstructured",type="triangle";fullPerCell=10;minimumPerCell=3;end
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement(type,1,conformity="L2"));
            coefficients=space.fit(@(X)1+X(1,:)+2*X(2,:));
            result=mdemat.common.execution.exampleResult("elliptic","budget",meshType, ...
                solution=struct('Space',space,'U',coefficients));
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="fem",1));
            full=mdemat.application.experiment.plotResultView(result,descriptor,visible="off", ...
                maxPoints=fullPerCell*space.NMeshElements);
            test.verifyEqual(full.Points,fullPerCell*space.NMeshElements);
            coarse=mdemat.application.experiment.plotResultView(result,descriptor,visible="off", ...
                maxPoints=minimumPerCell*space.NMeshElements);
            test.verifyEqual(coarse.Points,minimumPerCell*space.NMeshElements);
            patches=findall(coarse.Figures,'Type','patch');test.assertNotEmpty(patches);
            % One planar triangle/quad per element at the minimum closed
            % resolution; no shared vertex averages or omitted cells.
            faces=get(patches(1),'Faces');test.verifySize(faces,[space.NMeshElements,minimumPerCell]);
            test.verifyEqual(numel(unique(faces)),minimumPerCell*space.NMeshElements);
            test.verifyEqual(result.Solution.U,coefficients);
            test.verifyError(@()mdemat.application.experiment.plotResultView(result,descriptor,visible="off", ...
                maxPoints=minimumPerCell*space.NMeshElements-1),'mdemat:experiment:PlotBudget');
            test.verifyNumElements(setdiff(findall(groot,'Type','figure'),before),2);
        end
        function periodicNodalViewClosesOnlyTheKnownPeriodicEndpoint(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            grid=mdemat.data.mesh.Grid.uniform([0,1],4);
            solution=struct('Grid',grid,'Location',"node",'Periodic',true,'Values',[1;2;1;0],'Time',.2);
            result=mdemat.common.execution.exampleResult("parabolic","heat","structured",solution=solution);
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
            output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.verifyEqual(output.Points,5);test.verifyEqual(solution.Values,[1;2;1;0]);
        end
        function multidimensionalLocationsRespectEachActualAxis(test,location)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            grid=mdemat.data.mesh.Grid.uniform([0,1,0,1],[4,3]);axes=grid.Vertices;
            axes{1}=axes{1}(1:end-1);
            if location(2)=="cellcenter",centers=grid.Centroids;axes{2}=centers{2};end
            [x,y]=ndgrid(axes{:});values=sin(2*pi*x(:))+y(:);
            solution=struct('Grid',grid,'Location',location,'Periodic',[true,false],'Values',values);
            result=mdemat.common.execution.exampleResult("elliptic","nodal","structured",solution=solution);
            presentation=mdemat.application.experiment.resultPresentation(result);
            descriptor=presentation.Views(find([presentation.Views.Kind]=="fdm",1));
            output=mdemat.application.experiment.plotResultView(result,descriptor,visible="off");
            test.verifyEqual(output.Points,5*numel(axes{2}));
            test.verifyEqual(result.Solution.Values,values);test.verifyNumElements(output.Figures,1);
        end
        function methodContainersKeepTheirOwnFieldsPathsAndLabels(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],2);
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
            u=space.fit(@(X)1+X(1,:));q=space.fit(1);
            solution=struct('H1',struct('U',u,'Q',q),'LDG',struct('U',2*u,'Q',2*q));
            result=mdemat.common.execution.exampleResult("elliptic","comparison","structured", ...
                solution=solution,details=struct('Spaces',struct('H1',space,'LDG',space)));
            presentation=mdemat.application.experiment.resultPresentation(result);
            fields=presentation.Views([presentation.Views.Kind]=="fem");test.verifyNumElements(fields,4);
            primary=fields([fields.Field]=="U");test.verifyNumElements(primary,2);
            test.verifyEqual(primary(1).Path,{'Solution','H1'});
            test.verifyEqual(primary(2).Path,{'Solution','LDG'});
            test.verifyEqual(primary(1).SpacePath,{'Details','Spaces','H1'});
            test.verifyEqual(primary(2).SpacePath,{'Details','Spaces','LDG'});
            test.verifySubstring(primary(1).Title,'H1');test.verifySubstring(primary(2).Title,'LDG');
        end
        function trajectoriesAndPhasePortraitsUseOnlyStoredAcceptedValues(test)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            times=[0,.1,.2];values=[1,2,3;4,5,6];
            details=struct('times',{{times}},'solutions',{{values}},'names',{{'method'}});
            result=mdemat.common.execution.exampleResult("ode","trajectory","notApplicable",details=details);
            presentation=mdemat.application.experiment.resultPresentation(result);
            phase=presentation.Views(find([presentation.Views.Kind]=="phase",1));
            output=mdemat.application.experiment.plotResultView(result,phase,visible="off");
            line=findall(output.Figures,'Type','line');test.verifyNumElements(line,1);
            test.verifyEqual(line.XData(:),values(1,:).');test.verifyEqual(line.YData(:),values(2,:).');
            test.verifyEqual(output.Points,3);
        end
        function stoppedKineticResultsCanProducePhysicalViewsWithoutPriorPlots(test,kineticEntry)
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest(kineticEntry,exampleTestOptions(kineticEntry,struct('plot',false))));
            test.addTeardown(@()delete(owner));listener=addlistener(owner,'Changed',@stopAtAccepted);
            test.addTeardown(@()delete(listener));result=owner.run();
            test.assertEqual(owner.State,"PARTIAL");dofs=result.State.Dofs;history=result.State.History;
            presentation=mdemat.application.experiment.resultPresentation(result);
            view=presentation.Views(find([presentation.Views.Kind]=="kinetic"& ...
                [presentation.Views.Field]=="Density",1));
            test.assertNotEmpty(view);output=mdemat.application.experiment.plotResultView(result,view,visible="off");
            test.verifyNumElements(output.Figures,1);test.verifyGreaterThan(output.Points,0);
            test.verifyEqual(result.State.Dofs,dofs);test.verifyEqual(result.State.History,history);
            test.verifyEmpty(owner.ObservationErrors);
        end
        function manyTimeStepTracesKeepOneLegendEntryAndColorPerMethod(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            before=findall(groot,'Type','figure');test.addTeardown(@()closeNewFigures(before));
            visible=get(groot,'DefaultFigureVisible');test.addTeardown(@()set(groot,'DefaultFigureVisible',visible));
            set(groot,'DefaultFigureVisible','off');viewer=mdematstudy.LiveTrajectory(true,"legend grouping");
            for index=1:60
                viewer.update("Be / dt="+index,[0,.1],[index,index+1],2,true);
            end
            viewer.update("Exrk4 / dt=.1",[0,.1],[3,4],2,true);
            ax=findall(viewer.Figures,'Type','axes');traces=findall(ax,'Type','line');
            test.verifyNumElements(traces,61);
            shown=arrayfun(@(item)string(item.HandleVisibility)=="on",traces);
            test.verifyEqual(nnz(shown),2);
            be=traces(arrayfun(@(item)string(item.DisplayName)=="Be",traces));
            colors=vertcat(be.Color);test.verifySize(unique(colors,'rows'),[1,3]);
            legend=findall(viewer.Figures,'Type','legend');test.verifyNumElements(legend,1);
            test.verifyEqual(string(legend.String(:)),["Be";"Exrk4"]);
            test.verifyEqual(string(legend.AutoUpdate),"off");
        end
    end
end
function stopAtAccepted(owner,~)
if owner.State=="RUNNING"&&isfield(owner.Progress,'Boundary')&& ...
        ismember(string(owner.Progress.Boundary.Kind),["accepted","solved"])
    owner.cancel();
end
end
function closeNewFigures(before)
figures=setdiff(findall(groot,'Type','figure'),before);delete(figures(isgraphics(figures)));
end
