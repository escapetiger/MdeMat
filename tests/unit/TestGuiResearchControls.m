classdef TestGuiResearchControls < matlab.unittest.TestCase
    % Actual typed controls edit one flat record without starting mathematics.
    methods (Test)
        function timeAndStepEditsNeedNoHiddenExecutionPreset(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("transportStudy");
            test.verifyFalse(isfield(app.Controls,'Mode'));test.verifyFalse(ismember("smoke",app.Controls.Editor.Names));
            test.verifyEmpty(fieldnames(app.parameters()));
            editOption(app,"finalTime","0.075");editOption(app,"dt","0.001");parameters=app.parameters();
            test.verifyFalse(isfield(parameters,'smoke'));test.verifyEqual(parameters.finalTime,.075);test.verifyEqual(parameters.dt,.001);
            request=mdemat.application.experiment.validateRequest(app.SelectedId,parameters);
            test.verifyEqual(request.Parameters.finalTime,.075);
            app.selectExample("protheroRobinsonExample");editOption(app,"finalTime","0.16");editOption(app,"explicitStep","0.002");
            parameters=app.parameters();test.verifyEqual(parameters.finalTime,.16);test.verifyEqual(parameters.explicitStep,.002);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function physicalDataArgumentsAreEditableThroughActualTypedInputs(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            examples=["protheroRobinsonExample","protheroRobinsonConvergenceStudy","heatEquationExample","vanDerPolExample"];
            keys=["lambda","lambda","diffusivity","initialState"];values={-70,-25,2.5,[1,-.2]};
            for index=1:numel(examples)
                app.selectExample(examples(index));app.selectSettings("physics");
                test.verifyTrue(ismember(keys(index),app.Controls.Editor.VisibleNames));
                app.Controls.Editor.setValue(keys(index),values{index});parameters=app.parameters();
                test.verifyEqual(parameters.(keys(index)),values{index});test.verifyFalse(isfield(parameters,'smoke'));
                request=mdemat.application.experiment.validateRequest(examples(index),parameters);
                test.verifyEqual(request.Parameters.(keys(index)),values{index});
            end
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function filteringRetainsTheRestOfTheCanonicalOptionsRecord(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            app.setParameters(struct('finalTime',.1,'dt',.003,'levels',3));
            searchOptions(app,"finalTime");editOption(app,"finalTime","0.2");
            searchOptions(app,"dt");editOption(app,"dt","0.004");searchOptions(app,"a key that is not in this experiment");
            test.verifyEmpty(app.Controls.Editor.VisibleNames);values=app.parameters();
            test.verifyEqual(values.finalTime,.2);test.verifyEqual(values.dt,.004);test.verifyEqual(values.levels,3);
            searchOptions(app,"");app.selectSettings("study");test.verifyEqual(app.Controls.Editor.controls("finalTime").Input.Value,.2);
            app.selectSettings("algorithm");test.verifyEqual(string(app.Controls.Editor.controls("dt").Input.Value),"0.004");
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function resetReallyRestoresInheritanceInTheOnlyEditor(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            app.setParameters(struct('finalTime',.1,'dt',[]));app.resetOption("finalTime");values=app.parameters();
            test.verifyFalse(isfield(values,'finalTime'));test.verifyTrue(isfield(values,'dt'));test.verifyEmpty(values.dt);
            app.resetOption("dt");values=app.parameters();test.verifyFalse(isfield(values,'dt'));test.verifyFalse(isfield(values,'research'));
            test.verifyFalse(isfield(app.Controls,'Research'));test.verifyFalse(isfield(app.Controls,'Specific'));test.verifyFalse(isfield(app.Controls,'Parameters'));
            test.verifyError(@()app.setParameters(struct('research',struct())), 'mdemat:experiment:UnknownParameter');
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function structuredTextCannotExecuteCodeOrRenameSourceKeys(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            marker=fullfile(temp.Folder,'must-not-be-written.txt');expression="fopen('"+replace(string(marker),"'","''")+"','w')";
            editOption(app,"dt",expression);test.verifyError(@()app.parameters(),'mdemat:experiment:ParameterRows');test.verifyFalse(isfile(marker));
            editOption(app,"dt","0.001");row=app.Controls.Editor.controls("dt");row.Label.Text='Callback';
            test.verifyEqual(app.parameters().dt,.001);test.verifyFalse(isfield(app.parameters(),'Callback'));
            test.verifyError(@()app.Controls.Editor.setValue("Callback",1),'mdemat:experiment:UnknownParameter');
            test.verifyFalse(isfile(marker));test.verifyEmpty(app.Controller);
        end
        function displaySettingsAndOptionsSurviveSaveLoadAndPreparedSession(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            test.verifyEqual(app.Controls.DisplayRate.Limits,[1,60]);test.verifyEqual(app.Controls.DisplayRate.Value,20);
            test.verifyEqual(app.Controls.VisualBudget.Limits,[1,100]);test.verifyEqual(app.Controls.VisualBudget.Value,100);
            app.selectExample("transportStudy");app.setParameters(struct('finalTime',.2,'dt',.01,'plotTimes',[0,.1,.2]));
            definition=mdemat.application.experiment.exampleDefinition(app.SelectedId);test.verifyEqual(definition.SourceDefaults.frameRate,10);
            test.verifyEqual(string(app.Controls.DisplayRate.Visible),"off");
            app.Controls.Editor.setValue("frameRate",20);app.Controls.VisualBudget.Value=75;app.Controls.WorkerThreads.Value=2;app.Controls.PlotBudget.Value=6000;
            file=fullfile(temp.Folder,'options-session.json');app.saveConfiguration(file);record=mdemat.utils.io.readRecord(file);
            test.verifyEqual(record.Parameters.frameRate,20);test.verifyEqual(record.Execution.FrameRate,20);test.verifyEqual(record.Execution.VisualizationFraction,.75);
            app.Controls.Editor.setValue("frameRate",1);app.Controls.VisualBudget.Value=1;app.loadConfiguration(file);
            test.verifyEqual(app.parameters().frameRate,20);test.verifyEqual(string(app.Controls.DisplayRate.Visible),"off");
            test.verifyEqual(app.Controls.VisualBudget.Value,75);
            test.verifyEqual(app.parameters().finalTime,.2);test.verifyEqual(app.parameters().plotTimes,[0,.1,.2]);
            prepared=app.newSession(launch=false);test.addTeardown(@()removeDirectory(prepared.Directory));next=mdemat.utils.io.readRecord(prepared.Configuration);
            test.verifyFalse(prepared.Launched);test.verifyEqual(next.Execution,record.Execution);test.verifyEqual(next.Parameters,record.Parameters);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function oldSessionsUseCurrentDisplayDefaultsAndBoundsRemainUsable(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("transportStudy");
            legacy=struct('Schema','MdeMat.experimentConfiguration','Version','1.0.0','Example',app.SelectedId, ...
                'Parameters',struct('smoke',true),'Execution',struct('WorkerThreads',1,'MaxPlotPoints',12000));
            file=fullfile(temp.Folder,'legacy.json');mdemat.utils.io.writeRecord(file,legacy);
            app.Controls.DisplayRate.Value=3;app.Controls.VisualBudget.Value=8;app.loadConfiguration(file);
            definition=mdemat.application.experiment.exampleDefinition(app.SelectedId);
            test.verifyEqual(definition.SourceDefaults.frameRate,10);test.verifyEqual(string(app.Controls.DisplayRate.Visible),"off");
            test.verifyEqual(app.Controls.VisualBudget.Value,100);test.verifyFalse(isfield(app.parameters(),'smoke'));
            test.verifyFalse(isfield(app.parameters(),'frameRate'));
            inherited=app.newSession(launch=false);test.addTeardown(@()removeDirectory(inherited.Directory));
            record=mdemat.utils.io.readRecord(inherited.Configuration);test.verifyEqual(record.Execution.FrameRate,10);
            test.verifyFalse(isfield(record.Parameters,'frameRate'));
            for values=[1,1;60,100].'
                app.Controls.Editor.setValue("frameRate",values(1));app.Controls.VisualBudget.Value=values(2);
                prepared=app.newSession(launch=false);test.addTeardown(@()removeDirectory(prepared.Directory));record=mdemat.utils.io.readRecord(prepared.Configuration);
                test.verifyEqual(record.Parameters.frameRate,values(1));
                test.verifyEqual(record.Execution.FrameRate,values(1));test.verifyEqual(record.Execution.VisualizationFraction,values(2)/100);
            end
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function anExampleWithoutNativeFrameRateUsesTheVisiblePreviewFallback(test)
            temp=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            definition=mdemat.application.experiment.exampleDefinition(app.SelectedId);
            test.verifyFalse(isfield(definition.SourceDefaults,'frameRate'));test.verifyFalse(ismember("frameRate",app.Controls.Editor.Names));
            test.verifyEqual(string(app.Controls.DisplayRate.Visible),"on");test.verifyEqual(app.Controls.DisplayRate.Value,20);
            app.Controls.DisplayRate.Value=60;file=fullfile(temp.Folder,'preview-session.json');app.saveConfiguration(file);
            saved=mdemat.utils.io.readRecord(file);test.verifyEqual(saved.Execution.FrameRate,60);
            test.verifyFalse(isfield(saved.Parameters,'frameRate'));
            app.Controls.DisplayRate.Value=1;app.loadConfiguration(file);test.verifyEqual(app.Controls.DisplayRate.Value,60);
            saved.Execution=rmfield(saved.Execution,'FrameRate');legacy=fullfile(temp.Folder,'legacy-preview.json');
            mdemat.utils.io.writeRecord(legacy,saved);app.loadConfiguration(legacy);
            test.verifyEqual(app.Controls.DisplayRate.Value,20);test.verifyFalse(isfield(app.parameters(),'frameRate'));
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function aFractionalNativeFrameRateRetainsItsActualLimitInSessions(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("transportStudy");app.Controls.Editor.setValue("frameRate",.25);
            file=fullfile(folder.Folder,'fractional-rate.json');app.saveConfiguration(file);
            saved=mdemat.utils.io.readRecord(file);test.verifyEqual(saved.Execution.FrameRate,.25);
            test.verifyEqual(saved.Parameters.frameRate,.25);app.Controls.Editor.setValue("frameRate",10);
            app.loadConfiguration(file);test.verifyEqual(app.parameters().frameRate,.25);
            next=app.newSession(launch=false);test.addTeardown(@()removeDirectory(next.Directory));
            restored=mdemat.utils.io.readRecord(next.Configuration);
            test.verifyEqual(restored.Execution.FrameRate,.25);test.verifyEqual(restored.Parameters.frameRate,.25);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
    end
end
function editOption(app,name,text)
row=app.Controls.Editor.controls(name);
if row.Kind=="number",row.Input.Value=str2double(text);
elseif row.Kind=="json",row.Input.Value=cellstr(splitlines(string(text)));
else,row.Input.Value=char(text);end
callback=row.Input.ValueChangedFcn;callback(row.Input,struct());
end
function searchOptions(app,query)
if string(query)=="finalTime",app.selectSettings("study");elseif string(query)=="dt",app.selectSettings("algorithm");end
app.Controls.SpecificSearch.Value=char(query);callback=app.Controls.SpecificSearch.ValueChangedFcn;callback(app.Controls.SpecificSearch,[]);
end
function release(value)
if isvalid(value),delete(value);end
end
function removeDirectory(directory)
if isfolder(directory),rmdir(directory,'s');end
end
