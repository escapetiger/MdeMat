classdef TestQingWorkbench < matlab.unittest.TestCase
    % Research navigation, owned styling and bounded UI work are contracts.
    methods(Test)
        function paperAndInkThemeDoesNotChangeCallerGraphics(test)
            colour=get(groot,'DefaultFigureColor');font=get(groot,'DefaultUicontrolFontName');
            caller=figure('Visible','off','Color',[.2,.3,.4]);test.addTeardown(@()release(caller));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            test.verifyEqual(app.Figure.Color,app.Theme.Paper);
            test.verifyEqual(app.Controls.Run.BackgroundColor,app.Theme.Zhu);
            test.verifyEqual(app.Controls.Brand.FontName,char(app.Theme.HeadingFont));
            test.verifyEqual(get(groot,'DefaultFigureColor'),colour);
            test.verifyEqual(get(groot,'DefaultUicontrolFontName'),font);
            app.close();test.verifyTrue(isgraphics(caller));test.verifyEqual(caller.Color,[.2,.3,.4]);
        end
        function oneMathematicalProblemOffersDifferenceAndElementMethods(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("poissonExample");
            row=app.Controls.Editor.controls("method");test.verifyTrue(all(ismember(["fdm","h1","ldg"],string(row.Input.Items))));
            for method=["fdm","h1","ldg"]
                row=app.Controls.Editor.controls("method");position=find(cellfun(@(value)isequaln(value,method),row.ChoiceValues),1);
                row.Input.Value=row.ChoiceIds{position};callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
                values=app.parameters();test.verifyEqual(values.method,method);
                test.verifyEqual(app.SelectedId,"poissonExample");
            end
            test.verifyEmpty(app.Controller);
        end
        function mathematicalNavigationKeepsNamedLawsAndSeparatesUtilities(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.chooseFamily("hyperbolic");ids=string(app.Controls.Examples.ItemsData);
            test.verifyTrue(all(ismember(["burgersExample","coupledConservationExample"],ids)));
            test.verifyFalse(ismember("conservationLawExample",ids));
            app.chooseFamily("plasma");test.verifyFalse(ismember("mergePlasmaResults",string(app.Controls.Examples.ItemsData)));
            app.Controls.Utilities.Value='mergePlasmaResults';
            callback=app.Controls.Utilities.ValueChangedFcn;callback([],[]);
            test.verifyEqual(app.SelectedId,"mergePlasmaResults");test.verifyEqual(app.Page,"experiment");
            test.verifyEqual(string(app.Controls.Utilities.Value),"<tools>");
            test.verifyEmpty(app.Controller);
        end
        function executionThreadsAreSeparateFromMathematicalParameters(test)
            directory=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            threads=maxNumCompThreads();
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.Controls.WorkerThreads.Value=2;
            test.verifyFalse(isfield(app.parameters(),'WorkerThreads'));
            file=fullfile(directory.Folder,'experiment.json');app.saveConfiguration(file);
            saved=mdemat.utils.io.readRecord(file);test.verifyEqual(saved.Execution.WorkerThreads,2);
            app.Controls.WorkerThreads.Value=1;app.loadConfiguration(file);
            test.verifyEqual(app.Controls.WorkerThreads.Value,2);
            test.verifyEqual(maxNumCompThreads(),threads);
            old=rmfield(saved,'Execution');oldFile=fullfile(directory.Folder,'old.json');
            mdemat.utils.io.writeRecord(oldFile,old);app.loadConfiguration(oldFile);
            test.verifyEqual(app.Controls.WorkerThreads.Value,1);
        end
        function reportsExpandOnDemandAndProgressUpdatesAreCoalesced(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");
            app.setParameters(struct('resolution',8,'finalTime',.128,'dt',.001));
            run=app.runSelected(queued=false);test.addTeardown(@()release(run));
            test.verifyEqual(run.State,"COMPLETED");
            test.verifyEqual(app.InterfaceStatistics.FullReportPreviews,0);
            test.verifyLessThan(numel(findall(app.Controls.ReportTree)),250);
            test.verifyLessThan(app.InterfaceStatistics.Updates,run.ObservationReport.AcceptedSteps);
            app.Controls.ResultTabs.SelectedTab=app.Controls.ReportTab;
            callback=app.Controls.ResultTabs.SelectionChangedFcn;callback([],[]);
            test.verifyEqual(app.InterfaceStatistics.FullReportPreviews,1);
            callback([],[]);test.verifyEqual(app.InterfaceStatistics.FullReportPreviews,1);
            test.verifySubstring(join(string(app.Controls.Report.Value),newline),'Report.Provenance');
            tree=app.Controls.ReportTree;
            node=findNode(tree,"Report.Provenance.SourceIdentity");test.assertNotEmpty(node);
            test.verifyFalse(node.NodeData.Loaded);
            callback=tree.NodeExpandedFcn;callback([],struct('Node',node));
            test.verifyTrue(node.NodeData.Loaded);test.verifyNotEmpty(node.Children);
        end
    end
end

function result=findNode(parent,path)
result=[];
for node=reshape(parent.Children,1,[])
    data=node.NodeData;
    if isstruct(data)&&isfield(data,'Path')&&string(data.Path)==path,result=node;return;end
    result=findNode(node,path);if ~isempty(result),return;end
end
end

function release(value)
if isvalid(value),delete(value);end
end
