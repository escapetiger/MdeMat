classdef TestSolverResearchEntries < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    %TESTSOLVERRESEARCHENTRIES Exercise bounded ordinary runs and exact exports.
    properties (TestParameter)
        entry = {'elliptic/periodicPoissonStudy','elliptic/dirichletPoissonStudy', ...
            'hyperbolic/periodicTransportStudy','hyperbolic/inflowTransportStudy', ...
            'hyperbolic/discontinuousTransportStudy','parabolic/periodicDiffusionStudy', ...
            'parabolic/dirichletDiffusionStudy','parabolic/boundaryDrivenDiffusionStudy'}
    end
    methods (Test)
        function normalResearchProducesRealTablesAndPreservesTheirScope(testCase,entry)
            temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            factory = TestSolverResearchEntries.factory(testCase,entry);
            target = fullfile(temporary.Folder,'normal-output');
            options = TestSolverResearchEntries.parameters(entry);
            options.outputDirectory=string(target);
            figures = findall(groot,'Type','figure');
            % The fixture resolution declares its physical dimension; the
            % public example default need not match every research fixture.
            args=namedargs2cell(options);
            result = factory(args{:},dimension=numel(options.resolution), ...
                plot=false,outputDirectory=target);
            state=result.State;
            testCase.verifyEqual(findall(groot,'Type','figure'),figures);
            testCase.verifyTrue(isfolder(target));
            fields = fieldnames(state.Dofs);
            for index = 1:numel(fields)
                testCase.verifyTrue(all(isfinite(state.Dofs.(fields{index})),'all'));
            end
            if strcmp(entry,'hyperbolic/discontinuousTransportStudy')
                files = dir(fullfile(target,'*.mat'));
                testCase.assertNumElements(files,1);
                sample = mdemat.custom.execution.readStudySamples(fullfile(target,files.name));
                testCase.verifyEqual(sample,result.Details.Samples);
                testCase.verifyEqual(result.Report.Status,'COMPLETED');
                testCase.verifyEqual(result.Report.AcceptedStep,2);
                testCase.verifyEqual(result.Report.Time,.002,'AbsTol',eps);
                testCase.verifyEqual(result.Details.Reference.Status,'NOT_REQUESTED');
                return;
            end
            [restored,manifest] = mdemat.utils.io.readTables(fullfile(target,'assessment_manifest.json'));
            testCase.verifyEqual(restored,result.Tables);
            testCase.verifyEqual(manifest.Metadata.RunReport.Status,'COMPLETED');
            testCase.verifyEqual(manifest.Metadata.RunReport.RequestedLevels,2);
            expectedSolves = 2;
            if strcmp(entry,'parabolic/boundaryDrivenDiffusionStudy'), expectedSolves = 3; end
            testCase.verifyEqual(manifest.Metadata.RunReport.ActualSolves,expectedSolves);
            keys = fieldnames(result.Tables); testCase.assertNotEmpty(keys);
            for index = 1:numel(keys)
                value = result.Tables.(keys{index});
                testCase.verifyEqual(height(value),2);
                for name=reshape(string(fieldnames(options)),1,[])
                    testCase.verifyEqual(value.Properties.UserData.Options.(name),options.(name));
                end
                testCase.verifyTrue(isfield(value.Properties.UserData,'Identity'));
                testCase.verifyTrue(isfield(value.Properties.UserData,'RateStatus'));
                testCase.verifyTrue(isfield(value.Properties.UserData.ModelConfiguration.values,'nx'));
                if startsWith(entry,'elliptic/')
                    testCase.verifyEqual(value.Properties.UserData.ErrorScope,'Spatial discretization error');
                else
                    testCase.verifySubstring(value.Properties.UserData.ErrorScope,'Combined spatial and temporal error');
                end
                errorColumns = endsWith(value.Properties.VariableNames,'_Error');
                testCase.verifyTrue(all(isfinite(value{:,errorColumns}),'all'));
            end
            if ~startsWith(entry,'elliptic/')
                for index = 1:numel(manifest.Metadata.RunReport.Levels)
                    run = manifest.Metadata.RunReport.Levels{index}.Run;
                    testCase.verifyEqual(run.Time,.002,'AbsTol',eps);
                    testCase.verifyEqual(run.AcceptedStep,2);
                end
            end
        end

        function normalNoWriteDoesNotCreateDestination(testCase,entry)
            temporary = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            factory = TestSolverResearchEntries.factory(testCase,entry);
            target = fullfile(temporary.Folder,'must-not-exist');
            options = TestSolverResearchEntries.parameters(entry);
            figures = findall(groot,'Type','figure');
            args=namedargs2cell(options);
            result = factory(args{:},dimension=numel(options.resolution),plot=false);
            testCase.verifyFalse(isfolder(target));
            state=result.State;
            testCase.verifyEqual(findall(groot,'Type','figure'),figures);
            testCase.verifyNotEmpty(state.Dofs.U); testCase.verifyNotEmpty(result);
        end

        function optionsRejectIncompatiblePhysicsAndHonorExplicitNumericalControls(testCase)
            factory = TestSolverResearchEntries.factory(testCase,'parabolic/periodicDiffusionStudy');
            testCase.verifyError(@()factory(diffusion=-.2,plot=false), ...
                'mdemat:example:Diffusion');
            args=namedargs2cell(exampleTestOptions(string(func2str(factory)),struct( ...
                'resolution',2,'degree',1,'levels',1,'finalTime',.003,'dt',.001)));
            result=factory(args{:});
            testCase.verifyEqual(result.State.AcceptedTime,.003,AbsTol=eps);
            testCase.verifyEqual(result.Report.RequestedLevels,1);
            testCase.verifyEqual(result.Details.Options.Effective.finalTime,.003);
        end
    end
    methods (Static,Access=private)
        function factory = factory(testCase,entry)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            source = fullfile(root,'toolbox','examples',entry);
            [folder,name] = fileparts(source);
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
            clear(name);
            factory=exampleTestFactory(name);name=func2str(factory);source=fullfile(folder,name);
            testCase.assertEqual(which(name),[source,'.m']);
        end

        function options = parameters(entry)
            cells = 2;
            if ismember(entry,{'elliptic/dirichletPoissonStudy','hyperbolic/periodicTransportStudy'}),cells=[2,2];end
            options=struct('resolution',cells,'degree',1,'verbose',0);
            if ~startsWith(entry,'elliptic/')
                options.finalTime=.002;options.dt=.001;
            end
            if ~strcmp(entry,'hyperbolic/discontinuousTransportStudy'),options.levels=2;end
            options.dimension=numel(cells);[~,name]=fileparts(entry);
            [~,options]=mdemat.application.experiment.migrateSavedExample(string(name),options);
        end
    end
end
