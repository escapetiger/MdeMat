classdef TestUnifiedOptionBinding < matlab.unittest.TestCase
    % Reviewed external data is immutable input to one numerical invocation.
    methods (TestClassSetup)
        function realExamples(test)
            root=mdemat.utils.environment.toolboxRoot();
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples','parabolic')));
        end
    end
    methods (Test)
        function fileChangedAfterReviewCannotStartAWorker(test)
            [file,values]=preset(test);request=mdemat.application.experiment.validateRequest("heatExample",struct('configFile',file));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            values.finalTime=.04;mdemat.application.experiment.writeOptions(file,values,overwrite=true);
            test.verifyError(@()owner.queue(isolated=true),'mdemat:experiment:ConfigurationChanged');
            test.verifyEqual(owner.State,"IDLE");test.verifyEmpty(owner.Result);
            test.verifyEqual(owner.WorkerInfo.Directory,"");test.verifyTrue(isnan(owner.WorkerInfo.PID));
        end
        function editingTheFileDuringAcceptedStepsCannotChangeTheRunningEquation(test)
            [file,values]=preset(test);request=mdemat.application.experiment.validateRequest("heatExample",struct('configFile',file));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            edited=false;listener=addlistener(owner,'Changed',@editAfterCommit);test.addTeardown(@()delete(listener));
            actual=owner.run();test.verifyTrue(edited);test.verifyEqual(owner.State,"COMPLETED");
            test.verifyEqual(actual.Solution.Time,.02,AbsTol=2*eps(.02));
            test.verifyEqual(actual.Details.Options.FileSHA256,request.Configuration.FileSHA256);
            test.verifyEqual(actual.Details.Options.Effective.resolution,8);
            test.verifyEqual(actual.Details.Options.Origins.resolution,"file");
            next=mdemat.application.experiment.validateRequest("heatExample",struct('configFile',file));
            test.verifyNotEqual(next.Configuration.FileSHA256,request.Configuration.FileSHA256);
            test.verifyError(@()owner.run(),'mdemat:experiment:ConfigurationChanged');
            test.verifyEqual(owner.LastSuccessfulResult.Solution.Values,actual.Solution.Values);
            function editAfterCommit(~,~)
                if ~edited&&isfield(owner.Progress,'AcceptedStep')&&owner.Progress.AcceptedStep>=1
                    edited=true;values.finalTime=.04;values.resolution=16;
                    mdemat.application.experiment.writeOptions(file,values,overwrite=true);
                end
            end
        end
        function commandLineAndControlledInvocationUseExactlyTheSameOptions(test)
            [file,~]=preset(test);direct=heatExample(configFile=file,finalTime=.03);
            request=mdemat.application.experiment.validateRequest("heatExample",struct('configFile',file,'finalTime',.03));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            actual=owner.run();test.verifyEqual(actual.Solution.Values,direct.Solution.Values);
            test.verifyEqual(actual.Solution.Time,direct.Solution.Time);
            test.verifyEqual(actual.Tables,direct.Tables);
            test.verifyEqual(actual.Details.Options.Origins.finalTime,"explicit");
            test.verifyEqual(actual.Details.Options.Origins.resolution,"file");
            test.verifyEqual(actual.Details.Options.Effective,direct.Details.Options.Effective);
            report=mdemat.application.experiment.scientificReport(actual);
            test.verifyEqual(report.Provenance.Options.Effective.finalTime,.03);
            test.verifyEqual(report.Provenance.Options.Effective.resolution,8);
            test.verifyEqual(report.Provenance.Options.FileSHA256,actual.Details.Options.FileSHA256);
            test.verifyFalse(any(isfield(report.Provenance.Options,{'Defaults','FileValues'})));
        end
        function presetExporterPreservesMatricesAndNeverOverwritesImplicitly(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(folder.Folder,'options.json');values=struct('penalty',{{'','right';'left',''}},'limits',[1,Inf]);
            mdemat.application.experiment.writeOptions(file,values);
            text=fileread(file);test.verifySubstring(text,'"Inf"');test.verifySubstring(text,'[');
            test.verifyError(@()mdemat.application.experiment.writeOptions(file,struct()),'mdemat:experiment:OptionsFileExists');
            test.verifyEqual(fileread(file),text);
        end
        function utilityPositionalArgumentFollowsTheReviewedLiveDefault(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            input=fullfile(folder.Folder,'input');mkdir(input);
            writetable(table([1;2],[.1;.2],'VariableNames',{'level','error'}), ...
                fullfile(input,'LDI_FDGHS2_mass_epsilon1_tau01.csv'));
            definition=mdemat.application.experiment.exampleDefinition("mergePlasmaResults");
            file=definition.Source.DefaultFile;original=fileread(file);
            guard=onCleanup(@()restoreText(file,original)); %#ok<NASGU>
            defaults=jsondecode(original);defaults.groupBy="epsilon";
            mdemat.application.experiment.writeOptions(file,defaults,overwrite=true);
            output=fullfile(folder.Folder,'controlled');
            request=mdemat.application.experiment.validateRequest("mergePlasmaResults", ...
                struct('inputDir',string(input),'outputDir',string(output)));
            test.verifyEqual(request.EffectiveParameters.groupBy,"epsilon");
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            actual=owner.run();
            test.verifyEqual(actual.Details.GroupBy,"epsilon");
            test.verifyEqual(actual.Details.Options.Origins.groupBy,"default");
            test.verifyTrue(isfile(fullfile(output,'LDI_FDGHS2_mass_epsilon1_merged.csv')));
            test.verifyFalse(isfile(fullfile(output,'LDI_FDGHS2_mass_tau01_merged.csv')));
        end
        function nonemptyRuntimeDefaultIsNotReplacedByTheGuiObserver(test)
            definition=mdemat.application.experiment.exampleDefinition("burgersExample");
            file=definition.Source.DefaultFile;original=fileread(file);
            guard=onCleanup(@()restoreText(file,original)); %#ok<NASGU>
            defaults=jsondecode(original);
            defaults.runtime=struct('Level',0,'UpdateInterval',0,'MemoryEnabled',false,'MemoryInterval',.1);
            mdemat.application.experiment.writeOptions(file,defaults,overwrite=true);
            request=mdemat.application.experiment.validateRequest("burgersExample", ...
                struct('plot',false,'resolution',4,'degree',1, ...
                'finalTime',.004,'dt',.001,'cfl',[]));
            owner=mdemat.application.experiment.ExperimentRun(request);test.addTeardown(@()delete(owner));
            actual=owner.run();
            test.verifyEqual(owner.State,"COMPLETED");
            test.verifyEqual(actual.Details.Options.Effective.runtime,defaults.runtime);
            test.verifyEqual(actual.Details.Options.Origins.runtime,"default");
        end
    end
end
function restoreText(file,text)
stream=fopen(file,'w','n','UTF-8');guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
fprintf(stream,'%s',text);
end
function [file,values]=preset(test)
folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);file=fullfile(folder.Folder,'heat.json');
values=struct('resolution',8,'finalTime',.02,'dt',.01,'method',"fdm",'integrator',"be",'plot',false);
mdemat.application.experiment.writeOptions(file,values);
end
