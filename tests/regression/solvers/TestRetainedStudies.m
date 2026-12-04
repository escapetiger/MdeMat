classdef TestRetainedStudies < matlab.unittest.TestCase
    methods (TestClassSetup)
        function enableExplicitExampleParameters(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile( ...
                mdemat.utils.environment.projectRoot(),'tests','helpers')));
        end
    end
    %TESTRETAINEDSTUDIES Execute the original research builders at small size.
    properties (TestParameter)
        entry = {'elliptic/periodicPoissonStudy', 'elliptic/dirichletPoissonStudy', ...
            'hyperbolic/periodicTransportStudy', 'hyperbolic/inflowTransportStudy', ...
            'hyperbolic/discontinuousTransportStudy', 'parabolic/periodicDiffusionStudy', ...
            'parabolic/dirichletDiffusionStudy', 'parabolic/boundaryDrivenDiffusionStudy', ...
            'radiation/radiationConvergenceStudy', 'radiation/isotropicInflowExample', ...
            'radiation/gaussianRadiationExample', 'radiation/beamRadiationExample', ...
            'plasma/plasmaConvergenceStudy', 'plasma/plasmaTimeStudy', ...
            'plasma/plasmaReferenceStudy', 'plasma/plasmaOrderStudy', ...
            'plasma/plasmaAsymptoticStudy', 'plasma/plasmaCollisionExample'}
    end
    methods (Test)
        function originalEntryRunsItsRealModelAndReturnsAcceptedResults(testCase, entry)
            toolboxRoot = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            source = fullfile(toolboxRoot, 'toolbox', 'examples', entry);
            folder = fileparts(source);
            [~, name] = fileparts(source);
            originalPath = path;
            cleanup = onCleanup(@() path(originalPath));
            addpath(folder, '-begin');
            clear(name);
            factory=exampleTestFactory(name);name=func2str(factory);source=fullfile(folder,name);
            testCase.assertEqual(which(name), [source, '.m']);
            figures = findall(groot, 'Type', 'figure');
            outputDirectory = tempname;
            args=namedargs2cell(exampleTestOptions(string(entry),struct()));
            result = factory(args{:});
            state=result.State;
            testCase.verifyNotEmpty(state);
            testCase.verifyNotEmpty(result);
            testCase.verifyTrue(isa(state, 'mdemat.custom.execution.State'));
            fields = fieldnames(state.Dofs);
            for index = 1:numel(fields)
                coefficients = state.Dofs.(fields{index});
                testCase.verifyTrue(all(isfinite(coefficients(:))));
            end
            testCase.verifyEqual(findall(groot, 'Type', 'figure'), figures);
            testCase.verifyFalse(isfolder(outputDirectory));
            if startsWith(entry, 'radiation/') || startsWith(entry, 'plasma/')
                directory = tempname;
                mkdir(directory);
                remove = onCleanup(@() rmdir(directory, 's'));
                file = fullfile(directory, 'accepted.mat');
                state.save(file, omitCallbacks=true);
                restored = mdemat.custom.execution.loadStudyState(file, state);
                testCase.verifyEqual(restored.Dofs, state.Dofs);
                testCase.verifyEqual(restored.History, state.History);
                if ismethod(state, 'density')
                    nodes = state.XDisc.Element.Volume.Nodes;
                    testCase.verifyEqual(restored.density(nodes), state.density(nodes), 'AbsTol', 2e-13);
                end
            end
            if isstruct(result) && isfield(result.Details, 'execution')
                testCase.verifyEqual(result.Details.execution.steps, 2);
                testCase.verifyEqual(result.Details.times(end), 0.002, 'AbsTol', eps);
            end
            if strcmp(entry, 'radiation/radiationConvergenceStudy')
                % A velocity sequence is an aggregate over all selected
                % components, so its identity must not claim component 1.
                uName = ['U',sprintf('_%d',1:state.NVMacroDofs),'_sequence'];
                gName = ['G',sprintf('_%d',1:state.NVMicroDofs),'_sequence'];
                names=string(fieldnames(result.Tables));
                uNames=names(names==uName | endsWith(names,"_"+uName));
                gNames=names(names==gName | endsWith(names,"_"+gName));
                testCase.assertNotEmpty(uNames);testCase.assertNotEmpty(gNames);
                uName=char(uNames(1));gName=char(gNames(1));
                testCase.verifyNotEmpty(result.Tables.(uName));
                testCase.verifyNotEmpty(result.Tables.(gName));
                testCase.verifyTrue(all(isfinite(result.Tables.(uName).L2_Error)));
                testCase.verifyTrue(all(isfinite(result.Tables.(gName).L2_Error)));
                testCase.verifyFalse(isfield(result.Tables, 'F1'));
            end
        end

        function discontinuousStudyPersistsOnlyNumericSamples(testCase)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            originalPath = path;
            restore = onCleanup(@() path(originalPath));
            addpath(fullfile(root, 'toolbox', 'examples', 'hyperbolic'), '-begin');
            directory = tempname;
            mkdir(directory);
            remove = onCleanup(@() rmdir(directory, 's'));
            filename = fullfile(directory, 'sample.mat');
            args=namedargs2cell(exampleTestOptions("discontinuousTransportStudy",struct()));
            result = transportStudy(args{:});
            % Bounded numerical inputs create no implicit files; explicit numeric export is separate.
            testCase.verifyFalse(isfile(filename));
            mdemat.utils.io.writeRecord(filename, result.Details.Samples);
            sample = mdemat.custom.execution.readStudySamples(filename);
            testCase.verifyEqual(sample, result.Details.Samples);
            testCase.verifyEqual(size(sample.Points, 2), size(sample.Values.U, 1));
            testCase.verifyTrue(all(isfinite(sample.Values.U(:))));
            listing = whos('-file', filename);
            testCase.verifyTrue(all(ismember({listing.class}, ...
                {'double', 'single', 'logical', 'uint8'})));
        end
    end
end
