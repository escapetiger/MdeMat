classdef TestWorkbenchLayout < matlab.unittest.TestCase
    % Actual workflow navigation and numerical snapshot inspection contracts.
    methods (Test)
        function headersUseIndependentResizeContainersWithoutAResizeCallback(test)
            before=timerfindall;
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            brandGrid=app.Controls.Brand.Parent;sourceGrid=app.Controls.EditSource.Parent;
            test.verifyClass(brandGrid,'matlab.ui.container.GridLayout');
            test.verifyClass(sourceGrid,'matlab.ui.container.GridLayout');
            brandPanel=brandGrid.Parent;sourcePanel=sourceGrid.Parent;
            test.verifyClass(brandPanel,'matlab.ui.container.Panel');
            test.verifyClass(sourcePanel,'matlab.ui.container.Panel');
            test.verifyNotEqual(brandPanel,sourcePanel);
            test.verifyEqual(brandPanel.Parent,sourcePanel.Parent);
            test.verifyEqual(brandPanel.Parent.Parent,app.Figure);
            test.verifyEqual(brandPanel.Layout.Row,1);test.verifyEqual(brandPanel.Layout.Column,1);
            test.verifyEqual(sourcePanel.Layout.Row,2);test.verifyEqual(sourcePanel.Layout.Column,1);
            test.verifyEmpty(app.Figure.SizeChangedFcn);
            timers=setdiff(timerfindall,before);test.assertNumElements(timers,1);
            test.verifyEqual(string(timers.Name),"MdeMat workbench service");
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function englishWorkflowKeepsOneServiceAndStableEditors(test)
            timers=timerfindall;app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            test.verifyEqual(string(app.Controls.Workflow.ItemsData),["general","algorithm","physics","study","display","advanced"]);
            direct=app.Controls.Editor;input=direct.controls("resolution").Input;
            test.verifyFalse(isfield(app.Controls,'Research'));test.verifyFalse(isfield(app.Controls,'Specific'));test.verifyFalse(isfield(app.Controls,'Mode'));
            owned=setdiff(timerfindall,timers);test.assertNumElements(owned,1);test.verifyEqual(string(owned.Name),"MdeMat workbench service");
            for group=string(app.Controls.Workflow.ItemsData)
                app.selectSettings(group);test.verifyEqual(app.Controls.Editor,direct);
                test.verifyEqual(direct.controls("resolution").Input,input);test.verifyEqual(setdiff(timerfindall,timers),owned);
            end
            test.verifyEqual(app.Controls.DisplayRate.Value,20);test.verifyEqual(app.Controls.VisualBudget.Value,100);
            for control=reshape(findall(app.Figure),1,[])
                for property=["Text","Title","Placeholder","Tooltip"]
                    if ~isprop(control,property),continue;end
                    text=join(string(control.(property)),newline);test.verifyEmpty(regexp(char(text),'[\x{4E00}-\x{9FFF}]','once'),property);
                end
            end
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function hiddenCategoryEditsRemainAuthoritativeAndCanBeOmitted(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("protheroRobinsonExample");app.selectSettings("physics");
            app.Controls.Editor.setValue("lambda",-75);app.selectSettings("study");app.Controls.Editor.setValue("finalTime",.12);
            app.selectSettings("algorithm");parameters=app.parameters();test.verifyEqual(parameters.lambda,-75);test.verifyEqual(parameters.finalTime,.12);
            app.selectSettings("physics");app.Controls.SpecificSearch.Value='no matching parameter';
            changed=app.Controls.SpecificSearch.ValueChangedFcn;changed(app.Controls.SpecificSearch,[]);
            test.verifyEmpty(app.Controls.Editor.VisibleNames);test.verifyEqual(app.parameters().lambda,-75);
            app.Controls.SpecificSearch.Value='';changed(app.Controls.SpecificSearch,[]);app.resetOption("lambda");
            test.verifyFalse(isfield(app.parameters(),'lambda'));test.verifyEqual(app.parameters().finalTime,.12);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function intervalSchedulesEditOneOptionsRecordWithoutChangingTheHorizon(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.setParameters(struct('finalTime',.2));app.selectSettings("display");
            intervalInput=app.Controls.Editor.controls("plotInterval").Input;
            nodesInput=app.Controls.Editor.controls("plotTimes").Input;
            chooseSchedule(app,"interval");values=app.parameters();
            test.verifyEqual(values.finalTime,.2);test.verifyEqual(values.plotInterval,.01);
            test.verifyTrue(isfield(values,'plotTimes'));test.verifyEmpty(values.plotTimes);
            test.verifyEqual(string(app.Controls.Editor.controls("plotInterval").Source.Text),"Edited");
            test.verifyTrue(ismember("plotInterval",app.Controls.Editor.VisibleNames));
            test.verifyFalse(ismember("plotTimes",app.Controls.Editor.VisibleNames));
            app.Controls.Editor.setValue("plotInterval",.07);
            test.verifySubstring(string(app.Controls.TimeInterval.Text),'0.2');
            test.verifyEqual(string(app.Controls.ObservationCount.Text),"4 times / run");
            chooseSchedule(app,"times");values=app.parameters();
            test.verifyEmpty(values.plotInterval);test.verifyEqual(values.plotTimes,[0,.2]);
            app.Controls.Editor.setValue("plotTimes",[0,.3]);
            test.verifySubstring(string(app.Controls.FramePolicyNote.Text),'exceed T');
            chooseSchedule(app,"continuous");values=app.parameters();
            test.verifyEmpty(values.plotInterval);test.verifyEmpty(values.plotTimes);test.verifyEqual(values.finalTime,.2);
            test.verifyEqual(app.Controls.Editor.controls("plotInterval").Input,intervalInput);
            test.verifyEqual(app.Controls.Editor.controls("plotTimes").Input,nodesInput);
            test.verifyEmpty(app.Controller);test.verifyEmpty(app.InterfaceErrors);
        end
        function invalidTimeDraftStaysVisibleAndCannotStartAComputation(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            chooseSchedule(app,"interval");row=app.Controls.Editor.controls("plotInterval");
            row.Input.Value='not a number';callback=row.Input.ValueChangedFcn;callback(row.Input,[]);
            test.verifyEqual(row.Input.Value,'not a number');
            app.selectSettings("physics");app.refreshSource(force=true);app.selectSettings("display");
            test.verifyEqual(row.Input.Value,'not a number');test.verifyTrue(ismember("plotInterval",app.Controls.Editor.VisibleNames));
            test.verifySubstring(string(app.Controls.TimeInterval.Text),'needs correction');
            test.verifyError(@()app.runSelected(queued=false),'mdemat:experiment:ParameterRows');
            test.verifyEmpty(app.Controller);test.verifyEqual(row.Input.Value,'not a number');
            chooseSchedule(app,"continuous");test.verifyFalse(app.Controls.Editor.hasInvalidDraft());
            app.selectExample("anisotropicEllipticExample");app.selectSettings("display");
            test.verifySubstring(string(app.Controls.TimeInterval.Text),'Steady');
            test.verifyEqual(string(app.Controls.ObservationMode.Visible),"off");
        end
        function aConflictingPersonalScheduleRemainsVisibleAndCanBeRepaired(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);file=fullfile(folder.Folder,'schedule.json');
            mdemat.application.experiment.writeOptions(file,struct('finalTime',.2,'plotInterval',.01));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            app.setParameters(struct('configFile',string(file)));app.selectSettings("display");
            mdemat.application.experiment.writeOptions(file,struct('finalTime',.2,'plotInterval',.01,'plotTimes',[0,.2]),overwrite=true);
            app.refreshSource(force=true);
            test.verifyEqual(string(app.Controls.Run.Enable),"off");
            test.verifyTrue(all(ismember(["plotInterval","plotTimes"],app.Controls.Editor.VisibleNames)));
            chooseSchedule(app,"continuous");
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEmpty(request.EffectiveParameters.plotInterval);test.verifyEmpty(request.EffectiveParameters.plotTimes);
            test.verifyEqual(request.EffectiveParameters.finalTime,.2);test.verifyEmpty(app.Controller);
        end
        function displayAndAdvancedResourcesUseReadableAlignedControlsAtLaptopSize(test)
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.setParameters(struct('finalTime',.2,'plotInterval',.02));
            app.enterExperiment();app.selectSettings("display");app.Figure.Position=[20,20,1120,760];app.Figure.Visible='on';
            % Showing a preconfigured layout does not prepare a numerical
            % worker: this fixture verifies actual native geometry only.
            row=app.Controls.Editor.controls("plotInterval");app.Controls.Editor.scrollTo("plotInterval");
            awaitReadable(test,app.Controls.Editor.ScrollContainer,row.Input,[160,28]);
            awaitReadable(test,app.Controls.Editor.ScrollContainer,row.Reset,[40,28]);
            mode=getpixelposition(app.Controls.ObservationMode,true);input=getpixelposition(row.Input,true);
            test.verifyEqual(mode(1),input(1),'AbsTol',2);
            viewport=getpixelposition(app.Controls.Editor.Panel,true);test.verifyGreaterThanOrEqual(viewport(4),100);
            app.selectSettings("advanced");scroll(app.Controls.SettingsBody,app.Controls.ResourcePanel);
            for name=["WorkerThreads","PlotBudget","VisualBudget","DisplayRate","ScaleMode"]
                control=app.Controls.(name);awaitReadable(test,app.Controls.SettingsBody,control,[160,28]);
                rectangle=getpixelposition(control,true);test.verifyEqual(rectangle(1),input(1),'AbsTol',2);
                if isprop(control,'HorizontalAlignment'),test.verifyEqual(string(control.HorizontalAlignment),"left");end
            end
            test.verifyEqual(string(app.Controls.SettingsBody.Scrollable),"on");
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function timeNodesSurviveConfigurationAndFreshSessionPreparation(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.setParameters(struct('finalTime',.2,'plotTimes',[0,.03,.2]));
            file=fullfile(folder.Folder,'nodes.json');app.saveConfiguration(file);
            app.Controls.Editor.setValue("plotTimes",[]);app.loadConfiguration(file);
            test.verifyEqual(app.parameters().plotTimes,[0,.03,.2]);
            test.verifyFalse(isfield(app.Controls,'FramePolicy'));test.verifyFalse(isfield(app.Controls,'FrameTimes'));
            prepared=app.newSession(launch=false);test.addTeardown(@()removeDirectory(prepared.Directory));
            saved=mdemat.utils.io.readRecord(file);next=mdemat.utils.io.readRecord(prepared.Configuration);
            test.verifyEqual(next.Parameters.plotTimes,[0,.03,.2]);test.verifyEqual(next.Execution,saved.Execution);test.verifyFalse(prepared.Launched);
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function invalidTimeNodesCannotCreateANumericalRun(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            for value={[0,.2,.1],[0,0,1]}
                app.Controls.Editor.setValue("plotTimes",value{1});
                test.verifyError(@()app.saveConfiguration(fullfile(folder.Folder,'invalid.json')),'mdemat:example:PlotTimes');
            end
            for value=["[-1,0]","system('unsafe')"]
                input=app.Controls.Editor.controls("plotTimes").Input;input.Value=char(value);callback=input.ValueChangedFcn;callback(input,[]);
                test.verifyError(@()app.saveConfiguration(fullfile(folder.Folder,'invalid.json')),'mdemat:experiment:ParameterRows');
            end
            test.verifyFalse(isfile(fullfile(folder.Folder,'invalid.json')));test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function oneObservationScheduleIsValidatedEvenWithoutLivePlotting(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            app.setParameters(struct('plot',false,'plotTimes',[]));run=app.runSelected(queued=false);test.verifyEqual(run.State,"COMPLETED");
            test.verifyEmpty(run.CapturedFrames);accepted=mdemat.application.experiment.portableResult(run.Result);
            input=app.Controls.Editor.controls("plotTimes").Input;input.Value='invalid draft';callback=input.ValueChangedFcn;callback(input,[]);
            test.verifyError(@()app.runSelected(queued=false),'mdemat:experiment:ParameterRows');
            test.verifyEqual(mdemat.application.experiment.portableResult(run.Result),accepted);
            app.Controls.Editor.setValue("plotTimes",[0,.1]);file=fullfile(folder.Folder,'with-nodes.json');app.saveConfiguration(file);
            saved=mdemat.utils.io.readRecord(file);test.verifyEqual(saved.Parameters.plotTimes,[0,.1]);
            test.verifyFalse(isfield(saved.Execution,'VisualizationTimes'));test.verifyFalse(isfield(saved.Execution,'VisualizationMode'));
            app.loadConfiguration(file);test.verifyEqual(app.parameters().plotTimes,[0,.1]);
        end
        function retainedFrameReplayAndExportUseActualTimeWithoutATerminalView(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            app.selectExample("heatExample");app.setParameters(struct( ...
                'plot',false,'resolution',8,'finalTime',.02,'dt',.005,'plotTimes',[0,.006,.02]));
            run=app.runSelected(queued=false);test.verifyEqual(run.State,"COMPLETED");
            frames=run.CapturedFrames;test.assertGreaterThanOrEqual(numel(frames),2);
            test.verifyEqual(frames{end}.Data.Time,.02,'AbsTol',4*eps(.02));
            retained=mdemat.application.experiment.portableResult(run.Result);
            app.showCapturedFrame(1);
            test.verifyEqual(string(app.Controls.CapturedFrame.Value),"1");
            test.verifySubstring(string(app.Controls.ViewNote.Text),"t="+string(frames{1}.Data.Time));
            test.verifySubstring(string(app.Controls.CapturedFrame.Items{2}),"pass "+string(frames{1}.Capture.Pass));
            if strlength(string(frames{1}.Capture.Method))>0
                test.verifySubstring(string(app.Controls.CapturedFrame.Items{2}),string(frames{1}.Capture.Method));
            end
            % No terminal view can satisfy this export. The saved accepted
            % time-node packet must be used without a numerical callback.
            app.Controls.Views.Items={'No terminal view selected'};app.Controls.Views.ItemsData={'none'};app.Controls.Views.Value='none';
            caller=figure('Visible','off','Name','Snapshot export caller');test.addTeardown(@()release(caller));
            set(groot,'CurrentFigure',caller);figures=findall(groot,'Type','figure');
            file=fullfile(folder.Folder,'accepted-node.png');app.exportPlot(file);
            test.verifyTrue(isfile(file));test.verifyEqual(get(groot,'CurrentFigure'),caller);
            test.verifyEqual(findall(groot,'Type','figure'),figures);
            test.verifyEqual(mdemat.application.experiment.portableResult(run.Result),retained);
            app.selectExample("anisotropicEllipticExample");
            test.verifyEqual(string(app.Controls.CapturedFrame.Value),"latest");
            test.verifyEqual(string(app.Controls.CapturedFrame.Enable),"off");
            test.verifyError(@()app.showCapturedFrame(1),'mdemat:experiment:NoCapturedFrame');
        end
    end
end
function release(value)
if isvalid(value),delete(value);end
end
function removeDirectory(folder)
if isfolder(folder),rmdir(folder,'s');end
end

function chooseSchedule(app,selection)
app.Controls.ObservationMode.Value=char(selection);
callback=app.Controls.ObservationMode.ValueChangedFcn;callback(app.Controls.ObservationMode,[]);
end
function awaitReadable(test,container,control,minimum)
clock=tic;stable=0;rectangle=[];previous=[];
while toc(clock)<5
    drawnow;rectangle=getpixelposition(control,true);clip=getpixelposition(container.Parent,true);
    ready=all(rectangle(3:4)>=minimum)&&isInScrollView(container,control)&& ...
        all(rectangle(1:2)>=clip(1:2)-2)&&all(rectangle(1:2)+rectangle(3:4)<=clip(1:2)+clip(3:4)+2);
    if ready&&isequal(rectangle,previous),stable=stable+1;elseif ready,stable=1;else,stable=0;end
    if stable>=3,break;end
    previous=rectangle;pause(.02);
end
test.verifyTrue(stable>=3,"Control is outside the readable native viewport: "+string(jsonencode(rectangle)));
end
