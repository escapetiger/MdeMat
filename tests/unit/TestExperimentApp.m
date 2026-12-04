classdef TestExperimentApp < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    methods(Test)
        function windowOwnsOnlyItsOwnResourcesAndDoesNotRunOnSelection(test)
            caller=figure('Visible','off','Name','Caller');test.addTeardown(@()delete(caller));
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            test.verifyEmpty(app.Controller);test.verifyEqual(app.SelectedId,"anisotropicEllipticExample");
            test.verifyEqual(app.Page,"selection");
            test.verifyTrue(isgraphics(app.Figure));
            test.verifySubstring(join(string(app.Controls.Description.Value),newline),'Mathematical problem and significance');
            app.enterExperiment();test.verifyEqual(app.Page,"experiment");
            test.verifyEmpty(app.Controller);app.showSelection();test.verifyEqual(app.Page,"selection");
            app.selectExample("protheroRobinsonExample");
            test.verifyFalse(ismember("meshType",app.Controls.Editor.Names));
            app.close();test.verifyFalse(isvalid(app));test.verifyTrue(isgraphics(caller));
        end
        function exactConfigurationAndCompleteTablesRoundtrip(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("poissonExample");
            parameters=struct('meshType',"unstructured",'meshSeed',7,'resolution',[8,6]);
            app.setParameters(parameters);file=fullfile(temp.Folder,'experiment.json');
            edited=app.parameters();test.verifyEqual(edited.resolution,[8,6]);
            app.saveConfiguration(file);app.selectExample("heatExample");app.loadConfiguration(file);
            test.verifyEqual(app.SelectedId,"poissonExample");test.verifyEqual(app.parameters().meshType,"unstructured");
            restoredParameters=app.parameters();test.verifySize(restoredParameters.resolution,[1,2]);
            test.verifyEqual(restoredParameters.resolution,parameters.resolution);
            run=app.runSelected(isolated=false);started=tic;
            while ismember(run.State,["QUEUED","RUNNING"])&&toc(started)<30,pause(.025);end
            test.verifyEqual(run.State,"COMPLETED");
            test.verifyEmpty(run.ObservationErrors);
            memory=run.ObservationReport.Memory;
            if memory.Available&&isfinite(memory.EndBytes)
                test.verifySubstring(string(app.Controls.Resources.Text),sprintf('Sampled memory %.3f GiB',memory.EndBytes/2^30));
                test.verifySubstring(string(app.Controls.Resources.Text),sprintf('Sampled maximum %.3f GiB (not peak)',memory.SampledMaxBytes/2^30));
            else
                test.verifySubstring(string(app.Controls.Resources.Text),'Memory unavailable');
            end
            test.verifyFalse(contains(string(app.Controls.Progress.Text),'案例'));
            test.verifyClass(run.Result.Solution.Grid,'mdemat.data.mesh.Triangulation');
            test.verifyNotEmpty(app.Controls.Table.Data);
            test.verifyNotEmpty(app.Controls.ReportTree.Children);
            test.verifySubstring(join(string(app.Controls.Report.Value),newline),'Report.Status');
            node=findReportNode(app.Controls.ReportTree,"Report.Status");test.assertNotEmpty(node);
            expand(app.Controls.ReportTree,'all');app.Controls.ReportTree.SelectedNodes=node;
            callback=app.Controls.ReportTree.SelectionChangedFcn;callback([],struct('SelectedNodes',node));
            test.verifySubstring(join(string(app.Controls.Report.Value),newline),'COMPLETED');
            manifest=app.exportTables(fullfile(temp.Folder,'tables'));
            test.verifyEqual(mdemat.utils.io.readTables(manifest.ManifestFile),run.Result.Tables);
            test.verifyError(@()app.exportTables(fullfile(temp.Folder,'tables')),'mdemat:io:FileExists');
        end
        function invalidJsonCannotExecuteCodeOrChangeCallerFiles(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("plasmaOrderStudy");app.selectSettings("study");
            row=app.Controls.Editor.controls("runTests");test.verifyEqual(row.Kind,"json");
            row.Input.Value={'system("echo unsafe")'};callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
            test.verifyError(@()app.parameters(),'mdemat:experiment:ParameterRows');
            row.Input.Value={'{"parity":true,"parity":false}'};callback(row.Input,[]);
            test.verifyError(@()app.parameters(),'mdemat:experiment:ParameterRows');
            test.verifyFalse(isfield(app.Controls,'Parameters'));
            test.verifyEmpty(app.Controller);
            app.selectExample("burgersExample");
            for value=[NaN,-Inf,1i]
                test.verifyError(@()app.setParameters(struct('cfl',value)), ...
                    'mdemat:experiment:InvalidParameter');
            end
        end
        function queuedWindowCloseReleasesItsTimerWithoutDeletingCallerFigures(test)
            app=mdemat.experiments(visible="off");
            app.selectExample("poissonExample");run=app.runSelected(queued=false);
            listener=addlistener(run,'Changed',@closeQueued);test.addTeardown(@()deleteIfValid(listener));
            app.runSelected(isolated=false);drawnow;
            test.verifyFalse(isvalid(app));
            if isvalid(run),test.verifyEqual(run.State,"CANCELLED");delete(run);end
            function closeQueued(~,~)
                if run.State=="QUEUED",app.close();end
            end
        end
        function previewIsBoundedAndDoesNotChangeTypedScientificData(test)
            original=table((1:250).',(1:250).'+1i,'VariableNames',{'Index','Complex'});
            before=original;[view,description]=mdemat.application.experiment.previewTable(original,30);
            test.verifySize(view,[30,2]);test.verifySubstring(description,'30 / 250');
            test.verifyEqual(original,before);test.verifySubstring(view(1,2),'i');
        end
        function filteredSelectionAndExplicitSelectionKeepTheirIdentity(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.chooseFamily("parabolic");
            app.Controls.Search.Value='heatExample';
            callback=app.Controls.Search.ValueChangedFcn;callback([],[]);
            test.verifyEqual(app.SelectedId,"heatExample");
            test.verifyEqual(string(app.Controls.Examples.Value),app.SelectedId);
            app.Controls.Search.Value='no-such-example';callback([],[]);
            test.verifyEqual(string(app.Controls.Run.Enable),"off");
            app.selectExample("ellipticStudy");
            test.verifyEqual(app.SelectedId,"ellipticStudy");
            test.verifyEqual(string(app.Controls.Examples.Value),app.SelectedProblemId);
            test.verifyEqual(app.SelectedProblemId,"anisotropicEllipticExample");
            test.verifyEqual(string(app.Controls.ExperimentWorkflow.Value),app.SelectedId);
            test.verifySubstring(join(string(app.Controls.Help.Value),newline),'experiment');
        end
        function unboundedResearchLimitSurvivesConfigurationControls(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("plasmaCollisionExample");
            app.setParameters(struct('tau0Levels',[-2,Inf]));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(request.Parameters.tau0Levels,[-2,Inf]);
            file=fullfile(temp.Folder,'unbounded.json');app.saveConfiguration(file);
            app.loadConfiguration(file);
            restored=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(restored.Parameters.tau0Levels,[-2,Inf]);
        end
        function specificParameterRowsAreEditableAndNeverEvaluateCode(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("anisotropicEllipticExample");
            app.setParameters(struct('resolution',3,'method',"h1"));
            app.selectSettings("algorithm");app.Controls.Editor.setValue("resolution",4);app.Controls.Editor.setValue("method","ldg");
            value=app.parameters();test.verifyEqual(value.resolution,4);test.verifyEqual(value.method,"ldg");
            row=app.Controls.Editor.controls("resolution");row.Input.Value='system("unsafe")';callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
            test.verifyError(@()app.parameters(),'mdemat:experiment:ParameterRows');
            test.verifyEmpty(app.Controller);
        end
        function loadingSampleUsesDeclaredResearchAndDoesNotRun(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("heatEquationExample");definition=mdemat.application.experiment.exampleDefinition(app.SelectedId);
            app.enterExperiment();app.loadSample();value=app.parameters();
            expected=mdemat.application.experiment.validateRequest(app.SelectedId,definition.SampleParameters);
            actual=mdemat.application.experiment.validateRequest(app.SelectedId,value);
            for name=fieldnames(expected.Parameters).'
                test.verifyEqual(actual.Parameters.(name{1}),expected.Parameters.(name{1}));
            end
            test.verifyFalse(isfield(app.Controls,'Mode'));test.verifyFalse(isfield(value,'smoke'));test.verifyEmpty(app.Controller);
            app.showSelection();test.verifyEmpty(app.Controller);test.verifyEqual(app.Page,"selection");
        end
        function optionalTimeMethodsKeepEmptyDefaultsAndTheirRunnableSamples(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            % Empty character text is a valid scalar label, unlike an empty
            % optional method array, and must not turn into quoted JSON text.
            app.selectExample("diffusionStudy");app.setParameters(struct('codeVersion',''));
            value=app.parameters();test.verifyEqual(value.codeVersion,"");test.verifySize(value.codeVersion,[1,1]);
            app.selectExample("plasmaReferenceStudy");
            app.setParameters(struct('tau0',{{1,Inf}}));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(request.Parameters.tau0,[1,Inf]);test.verifyEmpty(app.Controller);
            for id=["burgersExample","coupledConservationExample","porousMediumExample", ...
                    "heatConservationStudy","affineDiffusionExample"]
                app.selectExample(id);app.selectSettings("algorithm");row=app.Controls.Editor.controls("integrator");
                test.verifyEqual(row.Kind,"dropdown",char(id));test.verifyEqual(string(row.Source.Text),"Default",char(id));
                current=find(strcmp(row.ChoiceIds,row.Input.Value),1);test.verifyEmpty(row.ChoiceValues{current},char(id));
                value=app.parameters();test.verifyFalse(isfield(value,'integrator'),char(id));
                request=mdemat.application.experiment.validateRequest(id,value);
                test.verifyFalse(isfield(request.Parameters,'integrator'),char(id));
                app.Controls.Editor.setValue("integrator",[]);
                value=app.parameters();test.verifyEqual(value.integrator,[],char(id));
                request=mdemat.application.experiment.validateRequest(id,value);
                test.verifyEmpty(request.Parameters.integrator,char(id));
                value.integrator="";
                test.verifyError(@()mdemat.application.experiment.validateRequest(id,value), ...
                    'mdemat:experiment:InvalidParameter');
                app.enterExperiment();app.loadSample();definition=mdemat.application.experiment.exampleDefinition(id);
                sample=mdemat.application.experiment.validateRequest(id,app.parameters());
                expected=mdemat.application.experiment.validateRequest(id,definition.SampleParameters);
                test.verifyEqual(sample.Parameters.integrator,expected.Parameters.integrator,char(id));
                test.verifyNotEmpty(sample.Parameters.integrator,char(id));test.verifyEmpty(app.Controller);
            end
            % Execute the actual unchanged default choice, not a sample or a
            % hand-built method object, through the same GUI request path.
            app.selectExample("affineDiffusionExample");
            definition=mdemat.application.experiment.exampleDefinition("affineDiffusionExample");
            app.setParameters(definition.DefaultParameters);run=app.runSelected(queued=false);
            test.addTeardown(@()deleteIfValid(run));
            test.verifyEqual(run.State,"COMPLETED");test.verifyFalse(isfield(run.Parameters,'integrator'));
            for method=["H1","LDG"]
                test.verifyEqual(string(run.Result.Report.(method).InnerReport.Method),"be");
            end
            test.verifyNotEmpty(run.Result.Solution);test.verifyEmpty(run.ObservationErrors);
        end
        function reportFormattingPreservesDeepFieldsWithoutObjectIntrospection(test)
            value=struct('Method',struct('Stages',struct('Accepted',struct('Time',.125,'Count',7))), ...
                'Batches',{{struct('Residual',[1e-3,2e-8]),struct('Status',"PARTIAL")}});
            lines=mdemat.application.experiment.formatReport(value);
            test.verifySubstring(join(lines,newline),'Report.Method.Stages.Accepted.Time = 0.125');
            test.verifySubstring(join(lines,newline),'Report.Batches{2}.Status = PARTIAL');
            timer=mdemat.utils.analyze.Timer();
            objectLines=mdemat.application.experiment.formatReport(timer);
            test.verifySubstring(join(objectLines,newline),'object internals are not inspected');
        end
        function timerFailureHasItsOwnExportableReportAndReturnsToSelection(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("heatExample");previous=app.runSelected(queued=false);
            test.verifyEqual(previous.State,"COMPLETED");
            historical=previous.Result;historicalReport=previous.LastSuccessfulReport;
            % Incompatible stationary/time options now fail before a worker.
            test.verifyError(@()mdemat.application.experiment.validateRequest("ellipticStudy", ...
                struct('experiment',"time")),'mdemat:experiment:InvalidParameter');
            preset=fullfile(temp.Folder,'changing-options.json');
            mdemat.application.experiment.writeOptions(preset,struct('finalTime',.01,'dt',.001));
            app.setParameters(struct('configFile',string(preset)));run=previous;changed=false;
            listener=addlistener(run,'Changed',@changePersonalFileBeforeInvocation);
            test.addTeardown(@()deleteIfValid(listener));
            run=app.runSelected(isolated=false);started=tic;
            while ismember(run.State,["QUEUED","RUNNING"])&&toc(started)<30,pause(.025);end
            test.verifyTrue(changed);test.verifyEqual(run.State,"FAILED");
            test.verifyEqual(run.Error.Identifier,'mdemat:experiment:ConfigurationChanged');
            test.verifyEmpty(run.ObservationErrors);test.verifyEmpty(run.Result);
            test.verifyNotEmpty(run.LastSuccessfulResult);
            test.verifyEqual(string(app.Controls.ResultSource.Value),"none");
            test.verifyTrue(ismember("history",string(app.Controls.ResultSource.ItemsData)));
            file=fullfile(temp.Folder,'failed-report.json');app.exportReport(file);record=mdemat.utils.io.readRecord(file);
            test.verifyEqual(string(record.Status),"FAILED");test.verifyEmpty(record.AcceptedTime);
            test.verifyEqual(string(record.Error.Identifier),"mdemat:experiment:ConfigurationChanged");
            test.verifyFalse(isfield(record,'AcceptedResult'),'The scientific summary must not duplicate raw coefficient/checkpoint records.');
            app.Controls.ResultSource.Value='history';callback=app.Controls.ResultSource.ValueChangedFcn;callback([],[]);
            file=fullfile(temp.Folder,'historical-report.json');app.exportReport(file);restored=mdemat.utils.io.readRecord(file);
            test.verifyEqual(restored.Status,"COMPLETED");test.verifyEmpty(fieldnames(restored.Error));
            test.verifyEqual(restored.AcceptedTime,historical.Solution.Time);
            test.verifyEqual(restored.Accuracy,historicalReport.Accuracy);
            test.verifyEqual(restored.Provenance.SourceIdentity,historicalReport.Provenance.SourceIdentity);
            test.verifyEqual(restored.Provenance.ResultSource,"history");
            test.verifyEqual(run.State,"FAILED",'Viewing history cannot alter the current attempt outcome.');
            app.showSelection();test.verifyEqual(app.Page,"selection");test.verifyEqual(run.State,"FAILED");
            function changePersonalFileBeforeInvocation(~,~)
                if run.State=="RUNNING"&&~changed
                    changed=true;
                    mdemat.application.experiment.writeOptions(preset,struct('finalTime',.02,'dt',.001),overwrite=true);
                end
            end
        end
        function opaquePartialFigureRecordsCanBeShownWithoutTransferringOwnership(test)
            caller=figure('Visible','off','Name','Partial figure caller');test.addTeardown(@()deleteIfValid(caller));
            panel=struct('Mode',"1d",'Field',"u",'ComponentId',1,'DatasetIds',"curve");
            session=mdemat.utils.visual.Visualizer(struct('Name',"partialField",'Size',[1,1],'Panels',panel),visible="off");
            test.addTeardown(@()session.finalize());
            samples=struct('curve',struct('Type',"numeric",'Data',struct('u', ...
                struct('Values',[0,1],'ComponentIds',1,'Coordinates',[0,1]))));
            session.render(samples);fieldFigure=session.getFigure("partialField");
            app=mdemat.experiments(visible="off");test.addTeardown(@()deleteIfValid(app));
            app.selectExample("diffusionStudy");app.setParameters(exampleTestOptions("diffusionStudy"));
            run=app.runSelected(isolated=false);run.cancel();requested=false;
            listener=addlistener(run,'Changed',@stopWithFigureReferences);test.addTeardown(@()deleteIfValid(listener));
            runningBefore=nnz(startsWith(run.Log,"Running: "));
            run.run();test.verifyEqual(nnz(startsWith(run.Log,"Running: "))-runningBefore,1);test.verifyTrue(requested);test.verifyEqual(run.State,"PARTIAL");
            test.verifyEqual(string(fieldFigure.Visible),"off");
            callback=app.Controls.ShowFigures.ButtonPushedFcn;callback([],[]);
            test.verifyEqual(string(fieldFigure.Visible),"on");test.verifyEqual(string(caller.Visible),"on");
            test.verifyEmpty(run.ObservationErrors);app.close();
            test.verifyTrue(isgraphics(fieldFigure));test.verifyTrue(isgraphics(caller));
            function stopWithFigureReferences(~,~)
                if run.State=="RUNNING"&&~requested&&isfield(run.Progress,'Boundary')&& ...
                        isfield(run.Progress.Boundary,'Kind')&&string(run.Progress.Boundary.Kind)=="accepted"
                    requested=true;control=mdemat.common.execution.currentControl();
                    control.addVisualization('Nested',struct('Session',session,'Figures',{{caller}}));run.cancel();
                end
            end
        end
    end
end
function deleteIfValid(app)
if isvalid(app),delete(app);end
end
function node=findReportNode(parent,path)
node=[];children=parent.Children;
for index=1:numel(children)
    child=children(index);data=child.NodeData;
    if isstruct(data)&&isfield(data,'Path')&&data.Path==path,node=child;return;end
    node=findReportNode(child,path);if ~isempty(node),return;end
end
end
