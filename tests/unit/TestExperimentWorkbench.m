classdef TestExperimentWorkbench < matlab.unittest.TestCase
    methods(Test)
        function categoriesPrecedeExamplesAndSearchStaysInTheCategory(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            test.verifyEqual(app.BrowsingFamily,"");
            test.verifyEqual(string(app.Controls.CategoryBody.Visible),"off");
            test.verifyNumElements(app.Controls.CategoryButtons,6);
            callback=app.Controls.CategoryButtons(1).ButtonPushedFcn;callback([],[]);
            family=app.BrowsingFamily;test.verifyNotEqual(family,"");
            ids=string(app.Controls.Examples.ItemsData);
            actual=app.Catalog(ismember(string({app.Catalog.Id}),ids));
            test.verifyTrue(all(string({actual.Family})==family));
            app.chooseFamily("ode");app.Controls.Search.Value='poisson';
            callback=app.Controls.Search.ValueChangedFcn;callback([],[]);
            test.verifyEqual(string(app.Controls.Enter.Enable),"off");
            app.selectExample("transportStudy");
            test.verifyEqual(app.BrowsingFamily,"hyperbolic");test.verifyEmpty(app.Controller);
            app.setParameters(struct('method',"uwdg"));
            app.showSelection();app.chooseFamily("hyperbolic");
            values=app.parameters();test.verifyEqual(values.method,"uwdg");
        end
        function problemCardsSelectRealWorkflowsAndKeepTheirMathematicalDefaults(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectProblem("poissonExample");app.setParameters(struct('resolution',[5,4]));
            expected=mdemat.application.experiment.exampleDefinition("poissonStudy");
            app.selectStudyKind("space");test.verifyEqual(app.SelectedStudyKind,"space");
            test.verifyTrue(ismember("poissonStudy",string(app.Controls.ExperimentWorkflow.ItemsData)));
            app.Controls.ExperimentWorkflow.Value='poissonStudy';
            callback=app.Controls.ExperimentWorkflow.ValueChangedFcn;callback([],[]);
            test.verifyEqual(app.SelectedId,"poissonStudy");test.verifyEqual(app.SelectedProblemId,"poissonExample");
            test.verifyEqual(string(app.Controls.Examples.Value),"poissonExample");
            test.verifyFalse(ismember("poissonStudy",string(app.Controls.Examples.ItemsData)));
            parameters=app.parameters();test.verifyEqual(parameters.dimension,app.SelectedDimension);
            test.verifyEqual(parameters.resolution,[5,4]);
            test.verifyEmpty(setdiff(string(fieldnames(parameters)),["dimension","resolution",reshape(string(fieldnames(expected.StudyPatches.space)),1,[])]));
            row=app.Controls.Editor.controls("resolution");
            shown=mdemat.application.experiment.parseParameterRows(expected, ...
                {'resolution',char(string(row.Input.Value)),'default'});
            shown=mdemat.application.experiment.validateOptions(shown,expected.Source.Parameters);
            test.verifyEqual(shown.resolution,[5,4]);
            test.verifyEqual(string(row.Source.Text),"Edited");
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(request.Id,"poissonStudy");
            test.verifyEqual(request.EffectiveParameters.resolution,[5,4]);
            app.setParameters(struct('resolution',10));app.selectProblem("poissonExample");
            test.verifyEqual(app.SelectedId,"poissonStudy");test.verifyEqual(app.parameters().resolution,10);
            test.verifyError(@()app.selectWorkflow("heatExample"),'mdemat:experiment:Workflow');
            test.verifyEqual(app.SelectedId,"poissonStudy");test.verifyEmpty(app.Controller);
            app.selectWorkflow("poissonExample");test.verifyEqual(app.parameters(), ...
                mdemat.application.experiment.exampleDefinition("poissonExample").DefaultParameters);
        end
        function aSavedWorkflowKeepsItsExactEntryAndOldModelDefaultsMigrateOnce(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("poissonStudy");app.setParameters(struct('resolution',10));
            file=fullfile(folder.Folder,'workflow.json');app.saveConfiguration(file);
            app.selectProblem("heatExample");app.loadConfiguration(file);
            test.verifyEqual(app.SelectedId,"poissonStudy");test.verifyEqual(app.SelectedProblemId,"poissonExample");
            test.verifyEqual(app.parameters().resolution,10);
            record=struct('Schema',"MdeMat.experimentConfiguration",'Version',"1.0.0", ...
                'Example',"conservationLawExample",'OptionsSchema',"flat", ...
                'Parameters',struct('equation',"linear-system",'shock',false,'plot',false));
            old=fullfile(folder.Folder,'old-system.json');mdemat.utils.io.writeRecord(old,record);
            app.loadConfiguration(old);test.verifyEqual(app.SelectedId,"coupledConservationExample");
            test.verifyEqual(app.parameters().dimension,1);test.verifyEqual(app.parameters().resolution,8);
            test.verifyFalse(isfield(app.parameters(),'equation'));test.verifyFalse(isfield(app.parameters(),'shock'));
            test.verifyNotEmpty(string(app.Controls.Status.Text));test.verifyEmpty(app.Controller);
        end
        function dimensionsAndStudyTypesFilterActualRecipesWithoutFakeOptions(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("transportStudy");test.verifyEqual(app.SelectedDimension,1);
            app.selectDimension(2);test.verifyEqual(app.SelectedDimension,2);test.verifyEqual(app.parameters().dimension,2);
            app.selectStudyKind("space");test.verifyEqual(app.SelectedStudyKind,"space");
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(request.EffectiveParameters.dimension,2);
            workflows=string(app.Controls.ExperimentWorkflow.ItemsData);
            for id=reshape(workflows,1,[])
                definition=mdemat.application.experiment.exampleDefinition(id);
                test.verifyTrue(ismember(2,definition.Dimensions));test.verifyTrue(ismember("space",string(definition.StudyKinds)));
            end
            app.selectExample("protheroRobinsonExample");
            test.verifyEqual(app.SelectedDimension,0);test.verifyFalse(isfield(app.parameters(),'dimension'));
            test.verifySubstring(string(app.Controls.ProblemDimension.Items{1}),'No spatial');
            test.verifyError(@()app.selectDimension(3),'mdemat:experiment:Dimension');
            app.selectExample("beamRadiationExample");test.verifyEqual(app.SelectedProblemId,"gaussianRadiationExample");
            test.verifyFalse(ismember("beamRadiationExample",string(app.Controls.Examples.ItemsData)));
            test.verifyTrue(ismember("gaussianRadiationExample",string(app.Controls.Examples.ItemsData)));
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function incompatibleDimensionEditsRetainScientificInputAndMatchingNavigation(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            app.setParameters(struct('dimension',1,'domainBounds',[0,1],'resolution',8));
            app.selectDimension(2);values=app.parameters();
            test.verifyEqual(values.dimension,2);test.verifyEqual(values.domainBounds,[0,1]);test.verifyEqual(values.resolution,8);
            test.verifyEqual(app.SelectedDimension,2);test.verifyEqual(app.Controls.ProblemDimension.Value,2);
            test.verifyEqual(string(app.Controls.Run.Enable),"off");
            test.verifyError(@()mdemat.application.experiment.validateRequest(app.SelectedId,values),'mdemat:example:Domain');
            app.Controls.Editor.setValue("domainBounds",[0,1,0,2]);
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());test.verifyEqual(request.EffectiveParameters.dimension,2);
            % Editing the same native dimension in Physics updates the filter,
            % while preserving a now-incompatible explicitly supplied domain.
            app.Controls.Editor.setValue("dimension",1);test.verifyEqual(app.SelectedDimension,1);
            test.verifyEqual(app.Controls.ProblemDimension.Value,1);test.verifyEqual(app.parameters().domainBounds,[0,1,0,2]);
            app.Controls.Editor.setValue("domainBounds",[0,1]);
            test.verifyEqual(string(app.Controls.Run.Enable),"on");test.verifyEmpty(app.Controller);
        end
        function validNavigationEditsRemainConsistentWhileAnotherFieldHasInvalidText(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            app.setParameters(struct('dimension',1,'resolution',8));row=app.Controls.Editor.controls("dt");
            row.Input.Value='unfinished';callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
            app.selectDimension(2);draft=app.Controls.Editor.snapshot();
            test.verifyEqual(draft.Explicit.dimension,2);test.verifyEqual(draft.RawDraft.dt,"unfinished");
            test.verifyEqual(app.SelectedDimension,2);test.verifyEqual(app.Controls.ProblemDimension.Value,2);
            app.selectStudyKind("simulation");draft=app.Controls.Editor.snapshot();
            test.verifyEqual(draft.Explicit.experiment,"simulation");test.verifyEqual(draft.RawDraft.dt,"unfinished");
            test.verifyEqual(app.SelectedStudyKind,"simulation");test.verifyEqual(string(app.Controls.StudyKind.Value),"simulation");
            test.verifyError(@()app.parameters(),'mdemat:experiment:ParameterRows');test.verifyEqual(string(app.Controls.Run.Enable),"off");
            test.verifyEmpty(app.Controller);
        end
        function studyTypesPreservePhysicsAndRejectAnIncompatibleAlgorithmAtomically(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            app.setParameters(struct('dimension',1,'resolution',8,'domainBounds',[0,2],'finalTime',.2));
            app.selectStudyKind("simulation");values=app.parameters();
            test.verifyEqual(values.domainBounds,[0,2]);test.verifyEqual(values.finalTime,.2);test.verifyEqual(values.resolution,8);
            test.verifyEqual(values.experiment,"simulation");
            app.selectExample("poissonExample");app.setParameters(struct('method',"h1"));before=app.parameters();
            test.verifyError(@()app.selectStudyKind("space"),'mdemat:experiment:InvalidParameter');
            test.verifyEqual(app.SelectedId,"poissonExample");test.verifyEqual(app.SelectedStudyKind,"simulation");
            test.verifyEqual(string(app.Controls.StudyKind.Value),"simulation");test.verifyEqual(app.parameters(),before);
            test.verifyEmpty(app.Controller);
        end
        function aCrossRecipeDimensionConflictRejectsWithoutLosingInput(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("poissonExample");app.setParameters(struct('resolution',[5,4]));before=app.parameters();
            test.verifyError(@()app.selectDimension(1),'mdemat:example:Resolution');
            test.verifyEqual(app.SelectedId,"poissonExample");test.verifyEqual(app.SelectedDimension,2);
            test.verifyEqual(app.Controls.ProblemDimension.Value,2);test.verifyEqual(app.parameters(),before);
            test.verifyEmpty(app.Controller);
        end
        function eachAlgorithmHasOneTypedControlAndAnExplicitReset(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            row=app.Controls.Editor.controls("method");control=row.Input;
            test.verifyTrue(all(ismember(["uwdg","sldg"],string(row.Input.Items))));
            selectEnum(app,"method","uwdg");test.verifyEqual(app.parameters().method,"uwdg");
            app.selectSettings("algorithm");selectEnum(app,"method","sldg");
            test.verifyEqual(app.Controls.Editor.controls("method").Input,control);test.verifyEqual(app.parameters().method,"sldg");
            selectEnum(app,"integrator","sdirk2");test.verifyEqual(app.parameters().integrator,"sdirk2");
            app.resetOption("method");test.verifyFalse(isfield(app.parameters(),'method'));
            test.verifyEqual(string(app.Controls.Editor.controls("method").Source.Text),"Default");test.verifyEmpty(app.Controller);
        end
        function postprocessingNeedsNoLivePlotAndExportsExactAcceptedData(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("poissonExample");app.setParameters(struct('plot',false,'meshType',"unstructured"));
            run=app.runSelected(queued=false);test.addTeardown(@()release(run));
            test.verifyEqual(run.State,"COMPLETED");test.verifyNotEmpty(app.Controls.Views.ItemsData);
            view=app.plotSelectedView(visible="off");test.addTeardown(@()releaseFigures(view));
            test.verifyNumElements(view.Figures,1);test.verifyTrue(isgraphics(view.Figures(1),'figure'));
            file=fullfile(temp.Folder,'accepted.mat');app.exportSolution(file);
            record=mdemat.utils.io.readRecord(file);
            test.verifyEqual(record.Result.Solution.Values,run.Result.Solution.Values);
            png=fullfile(temp.Folder,'solution.png');app.exportPlot(png);
            info=dir(png);test.verifyGreaterThan(info.bytes,1000);
            test.verifyError(@()app.exportPlot(png),'mdemat:io:FileExists');
            test.verifyTrue(run.ObservationReport.SourceIdentity.Consistent);
            app.selectExample("heatExample");test.verifyEqual(string(app.Controls.ResultSource.Value),"none");
            test.verifyError(@()app.plotSelectedView(visible="off"),'mdemat:experiment:NoResult');
            app.selectExample("poissonExample");test.verifyEqual(string(app.Controls.ResultSource.Value),"current");
            test.verifyEqual(run.State,"COMPLETED");
        end
        function preparedNewSessionPreservesParametersWithoutLaunching(test)
            request=mdemat.application.experiment.validateRequest("transportStudy", ...
                struct('method',"sldg",'plot',false));
            record=mdemat.application.experiment.openExperimentSession(request,launch=false);
            test.addTeardown(@()rmdir(record.Directory,'s'));
            test.verifyFalse(record.Launched);test.verifyTrue(isfile(record.Bootstrap));
            restored=mdemat.utils.io.readRecord(record.Configuration);
            test.verifyEqual(restored.Parameters,request.Parameters);
            code=fileread(record.Bootstrap);test.verifySubstring(code,'loadConfiguration');
            test.verifyFalse(contains(code,'clear classes'));
        end
        function defaultReconciliationPreservesEditsAndFlagsRemovedValues(test)
            old=mdemat.application.experiment.exampleDefinition("anisotropicEllipticExample");current=old;
            current.SourceDefaults.resolution=old.SourceDefaults.resolution+1;
            explicit=struct('resolution',old.SourceDefaults.resolution);
            [values,issues]=mdemat.application.experiment.reconcileExampleParameters(old,current,explicit);
            test.verifyEqual(values.resolution,old.SourceDefaults.resolution);test.verifyEmpty(issues);
            [omitted,issues]=mdemat.application.experiment.reconcileExampleParameters(old,current,struct());
            test.verifyFalse(isfield(omitted,'resolution'));test.verifyEmpty(issues);
            edited=struct('resolution',100);
            [values,~]=mdemat.application.experiment.reconcileExampleParameters(old,current,edited);
            test.verifyEqual(values.resolution,100);
            current.Parameters=current.Parameters(string({current.Parameters.Name})~="resolution");
            [values,issues]=mdemat.application.experiment.reconcileExampleParameters(old,current,edited);
            test.verifyEqual(values.resolution,100);test.verifyNotEmpty(issues);
        end
        function unreviewedSourceCannotRunThroughAQueuedConfiguration(test)
            request=mdemat.application.experiment.validateRequest("heatExample",struct());
            run=mdemat.application.experiment.ExperimentRun(request,sourceStamp="earlier-reviewed-source");
            test.addTeardown(@()release(run));
            test.verifyError(@()run.run(),'mdemat:experiment:SourceChangedBeforeRun');
            test.verifyEqual(run.State,"FAILED");test.verifyEmpty(run.Result);test.verifyEmpty(run.PartialResult);
            test.verifyEqual(run.ObservationReport.AcceptedSteps,0);
            test.verifyEqual(run.Error.Identifier,'mdemat:experiment:SourceChangedBeforeRun');
        end
    end
end
function release(value)
if isvalid(value),delete(value);end
end
function releaseFigures(value)
if isfield(value,'Session')&&~isempty(value.Session)&&isvalid(value.Session),value.Session.finalize();end
delete(value.Figures(isgraphics(value.Figures)));
end

function selectEnum(app,name,value)
row=app.Controls.Editor.controls(name);position=find(cellfun(@(item)isequaln(item,string(value)),row.ChoiceValues),1);
assert(~isempty(position),'mdemat:test:MethodChoice','The actual declared method must be offered.');
row.Input.Value=row.ChoiceIds{position};callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
end
