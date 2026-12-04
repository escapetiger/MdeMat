classdef TestUnifiedOptionGui < matlab.unittest.TestCase
    % Real GUI callbacks share one explicit-options draft and file provenance.
    methods (Test)
        function fileDefaultsFollowEditsButEqualExplicitValuesStayOwned(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'options.json');
            mdemat.application.experiment.writeOptions(file,struct('resolution',10,'finalTime',.2,'dt',.01,'plotInterval',.025));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            definition=mdemat.application.experiment.exampleDefinition("heatExample");explicit=definition.SourceDefaults.finalTime;
            app.setParameters(struct('configFile',string(file),'finalTime',explicit));
            patch=app.parameters();test.verifyEqual(sort(fieldnames(patch)),sort({'configFile';'finalTime'}));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,patch);
            test.verifyEqual(request.EffectiveParameters.resolution,10);test.verifyEqual(request.EffectiveParameters.finalTime,explicit);
            test.verifyEqual(request.Configuration.Origins.finalTime,"explicit");
            app.selectSettings("algorithm");row=app.Controls.Editor.controls("resolution");
            test.verifyEqual(string(row.Reset.Enable),"off");test.verifyEqual(row.Input.Value,10);test.verifyEqual(string(row.Source.Text),"Options file");
            mdemat.application.experiment.writeOptions(file,struct('resolution',12,'finalTime',.3,'dt',.002,'plotInterval',.05),overwrite=true);
            app.refreshSource(force=true);request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(request.EffectiveParameters.resolution,12);test.verifyEqual(request.EffectiveParameters.finalTime,explicit);
            app.selectSettings("study");app.resetOption("finalTime");
            patch=app.parameters();test.verifyFalse(isfield(patch,'finalTime'));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,patch);test.verifyEqual(request.EffectiveParameters.finalTime,.3);
            test.verifyEqual(request.EffectiveParameters.plotInterval,.05);
            test.verifySubstring(string(app.Controls.TimeInterval.Text),'0.3');
            test.verifyEqual(string(app.Controls.ObservationCount.Text),"7 times / run");
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function typedControlsDoNotShadowUnchangedFileValues(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);file=fullfile(folder.Folder,'options.json');
            output=string(fullfile(folder.Folder,'future-output'));
            mdemat.application.experiment.writeOptions(file,struct('meshType',"unstructured",'meshSeed',23,'outputDirectory',output));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            app.setParameters(struct('configFile',string(file)));
            mesh=app.Controls.Editor.controls("meshType");
            test.verifyEqual(string(mesh.Input.Items{strcmp(mesh.ChoiceIds,mesh.Input.Value)}),"unstructured");
            test.verifyEqual(app.Controls.Editor.controls("meshSeed").Input.Value,23);
            test.verifyEqual(string(app.Controls.Editor.controls("outputDirectory").Input.Value),output);
            patch=app.parameters();test.verifyEqual(fieldnames(patch),{'configFile'});
            seed=app.Controls.Editor.controls("meshSeed").Input;seed.Value=24;callback=seed.ValueChangedFcn;callback(seed,[]);
            patch=app.parameters();test.verifyEqual(patch.meshSeed,24);test.verifyFalse(isfield(patch,'meshType'));test.verifyFalse(isfield(patch,'outputDirectory'));
            test.verifyFalse(isfolder(output));test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function plainPresetAndGuiSessionHaveDistinctLosslessContracts(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'base.json');penalty={'','right';'left',''};
            mdemat.application.experiment.writeOptions(file,struct('operatorA',{penalty},'finalTime',.02));
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("plasmaCollisionExample");
            definition=mdemat.application.experiment.exampleDefinition(app.SelectedId);
            app.setParameters(struct('configFile',string(file),'degree',definition.SourceDefaults.degree));
            preset=fullfile(folder.Folder,'preset.json');app.exportOptions(preset);
            plain=jsondecode(fileread(preset));test.verifyFalse(isfield(plain,'Schema'));test.verifyFalse(isfield(plain,'configFile'));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,struct('configFile',string(preset)));
            test.verifyEqual(request.EffectiveParameters.operatorA,penalty);test.verifyEqual(request.EffectiveParameters.finalTime,.02);
            test.verifyEqual(request.EffectiveParameters.degree,definition.SourceDefaults.degree);
            session=fullfile(folder.Folder,'session.json');app.saveConfiguration(session);saved=mdemat.utils.io.readRecord(session);
            test.verifyEqual(string(saved.Schema),"MdeMat.experimentConfiguration");test.verifyEqual(string(saved.OptionsSchema),"flat");
            test.verifyTrue(isfield(saved,'Execution'));test.verifyTrue(isfield(saved.Parameters,'configFile'));
            test.verifyError(@()app.exportOptions(preset),'mdemat:experiment:OptionsFileExists');
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function legacyImportIsOneWayAndRejectsAmbiguousAliases(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            legacy=struct('smoke',false,'research',struct('config',struct('tFinal',.02,'dt',.001)));
            record=struct('Schema','MdeMat.experimentConfiguration','Version','1.0.0','Example',"heatExample",'Parameters',legacy);
            file=fullfile(folder.Folder,'legacy.json');mdemat.utils.io.writeRecord(file,record);app.loadConfiguration(file);
            patch=app.parameters();test.verifyFalse(isfield(patch,'research'));test.verifyEqual(patch.finalTime,.02);test.verifyEqual(patch.dt,.001);
            test.verifyError(@()mdemat.application.experiment.validateRequest("heatExample",legacy),'mdemat:experiment:UnknownParameter');
            next=fullfile(folder.Folder,'current.json');app.saveConfiguration(next);saved=mdemat.utils.io.readRecord(next);
            test.verifyFalse(isfield(saved.Parameters,'research'));test.verifyEqual(string(saved.OptionsSchema),"flat");
            definition=mdemat.application.experiment.exampleDefinition("heatExample");legacy.finalTime=.03;
            test.verifyError(@()mdemat.application.experiment.migrateSavedOptions(definition,legacy), ...
                'mdemat:experiment:LegacyConfigurationConflict');
            definition=mdemat.application.experiment.exampleDefinition("plasmaTimeStudy");
            legacy=struct('research',struct('config',struct('id',"ex01ldi", ...
                'ckptPrefix',"custom",'ckptPostfix',"run",'ckptFigureName',"solution")));
            imported=mdemat.application.experiment.migrateSavedOptions(definition,legacy);
            test.verifyEqual(imported.modelVariant,"ex01ldi");
            test.verifyEqual(imported.checkpointPrefix,"custom");
            test.verifyEqual(imported.checkpointPostfix,"run");
            test.verifyEqual(imported.checkpointFigureName,"solution");
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function onlyLegacySessionsTranslateEmptyInheritanceSentinels(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));
            record=struct('Schema','MdeMat.experimentConfiguration','Version','1.0.0', ...
                'Example',"periodicTransportStudy", ...
                'Parameters',struct('resolution',[],'degree',[],'levels',[]));
            file=fullfile(folder.Folder,'legacy-empty.json');mdemat.utils.io.writeRecord(file,record);
            app.loadConfiguration(file);patch=app.parameters();
            test.verifyFalse(any(isfield(patch,{'resolution','degree','levels'})));
            record.Parameters.research=struct('config',struct('nx',8,'xBasisOrder',2));
            mdemat.utils.io.writeRecord(file,record,overwrite=true);app.loadConfiguration(file);
            patch=app.parameters();test.verifyEqual(patch.resolution,8);test.verifyEqual(patch.degree,1);
            record.OptionsSchema='flat';record.Parameters=struct('resolution',[]);
            mdemat.utils.io.writeRecord(file,record,overwrite=true);
            test.verifyError(@()app.loadConfiguration(file),'mdemat:experiment:InvalidParameter');
            test.verifyEmpty(app.Controller);test.verifyFalse(app.workerStatus().Running);
        end
        function legacyCellMatricesRemainOneScalarOptionsRecord(test)
            definition=mdemat.application.experiment.exampleDefinition("plasmaCollisionExample");
            matrix={'','right';'left',''};config=struct();config.xOpAType=matrix;
            legacy=struct('research',struct('config',config));
            imported=mdemat.application.experiment.migrateSavedOptions(definition,legacy);
            test.verifySize(imported,[1,1]);test.verifyEqual(imported.operatorA,matrix);
            legacy.operatorA=matrix;
            imported=mdemat.application.experiment.migrateSavedOptions(definition,legacy);
            test.verifySize(imported,[1,1]);test.verifyEqual(imported.operatorA,matrix);
            legacy.operatorA={'left','';'','right'};
            test.verifyError(@()mdemat.application.experiment.migrateSavedOptions(definition,legacy), ...
                'mdemat:experiment:LegacyConfigurationConflict');
        end
        function liveFileRefreshCannotChangeOrCancelTheFrozenGuiExperiment(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'heat.json');
            values=struct('resolution',8,'finalTime',.02,'dt',.01,'method',"fdm", ...
                'integrator',"be",'plot',false);
            mdemat.application.experiment.writeOptions(file,values);
            app=mdemat.experiments(visible="off");test.addTeardown(@()release(app));app.selectExample("heatExample");
            app.setParameters(struct('configFile',string(file)));
            request=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            % Establish the real GUI controller before attaching the next
            % run's observer; avoid racing a queued single-shot timer.
            owner=app.runSelected(queued=false);changed=false;
            listener=addlistener(owner,'Changed',@editAcceptedFile);test.addTeardown(@()delete(listener));
            app.runSelected(queued=false);actual=owner.Result;
            test.verifyTrue(changed);test.verifyEqual(owner.State,"COMPLETED");
            test.verifyEqual(actual.Solution.Time,.02,AbsTol=2*eps(.02));
            test.verifyEqual(actual.Details.Options.FileSHA256,request.Configuration.FileSHA256);
            app.refreshSource(force=true);
            next=mdemat.application.experiment.validateRequest(app.SelectedId,app.parameters());
            test.verifyEqual(next.EffectiveParameters.finalTime,.03);
            test.verifyEqual(owner.Result.Solution.Time,.02,AbsTol=2*eps(.02));
            function editAcceptedFile(~,~)
                if ~changed&&owner.State=="RUNNING"&&isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>0
                    changed=true;values.finalTime=.03;
                    mdemat.application.experiment.writeOptions(file,values,overwrite=true);
                    app.refreshSource(force=true);
                end
            end
        end
    end
end
function release(value)
if isvalid(value),delete(value);end
end
