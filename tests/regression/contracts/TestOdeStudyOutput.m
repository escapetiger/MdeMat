classdef TestOdeStudyOutput < matlab.unittest.TestCase
    properties (TestParameter)
        entry = {'protheroRobinsonExample', 'heatEquationExample', ...
            'protheroRobinsonConvergenceStudy', 'vanDerPolExample', ...
            'stabilityRegionExample', 'stageInheritanceExample'}
    end
    methods (TestClassSetup)
        function addExamplePath(test)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'toolbox', 'examples', 'ode')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'toolbox','examples','parabolic')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers','methodDemos','ode')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'tests','helpers')));
        end
    end
    methods (Test)
        function unknownMethodsHaveTheDeclaredDiagnostic(test)
            for name=["protheroRobinsonExample","protheroRobinsonConvergenceStudy", ...
                    "vanDerPolExample","heatEquationExample"]
                factory=str2func(name);
                test.verifyError(@()factory(methods="not_a_method"), ...
                    'MATLAB:validators:mustBeMember');
            end
        end
        function explicitStudiesRetainRealDiagnosticsWithoutImplicitOutput(test, entry)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            target = fullfile(temporary.Folder, 'not-created');
            figures = findall(groot, 'Type', 'figure');
            factory = str2func(entry);
            if ismember(string(entry),["stabilityRegionExample","stageInheritanceExample"])
                % These source-only method fixtures retain their local protocol.
                output=evalc('result=factory(smoke=true);');
            else
                args=namedargs2cell(exampleTestOptions(string(entry)));
                output=evalc('result=factory(args{:});');
            end
            % Quiet studies still surface numerical diagnostics (for example,
            % GMRES may warn about the retained stiff nonlinear tolerance).
            % Reject routine narration and progress without masking warnings.
            narration = '(?m)^[ \t]*(?:={3,}|Solving |Testing |\[run\]|CFL stability limit)';
            test.verifyEmpty(regexp(output, narration, 'once'));
            test.verifyFalse(isfolder(target));
            test.verifyEqual(findall(groot, 'Type', 'figure'), figures);
            test.verifyNotEmpty(fieldnames(result.Tables));
            test.verifyEqual(result.Manifest.Status, 'DISABLED');
            test.verifyGreaterThanOrEqual(result.Details.StudyElapsedSeconds, 0);
            for index = 1:numel(result.Report.Runs)
                report = result.Report.Runs{index};
                test.verifyEqual(report.Schema, 'MdeMat.runReport');
                test.verifyTrue(ismember(report.Status, {'COMPLETED', 'FAILED'}));
                test.verifyFalse(report.Memory.PeakMeasured);
            end
            % Exercise the actual produced tables, including scientific identity
            % and runtime metadata, through the shared exact record protocol.
            manifest = mdemat.custom.execution.writeStudyTables(target, result.Tables, ...
                report=struct('Runs', {result.Report.Runs}), prefix="ode_diagnostics");
            restored = mdemat.utils.io.readTables(manifest.ManifestFile);
            test.verifyEqual(restored, result.Tables);
            if strcmp(entry, 'stageInheritanceExample')
                response = restored.OneStepResponses;
                expected = (1+1/101)*exp(-10*response.TimeStep) ...
                    -(-10*sin(response.TimeStep)+cos(response.TimeStep))/101;
                test.verifyEqual(response.ExactValue, expected, AbsTol=2e-15);
                test.verifyEqual(response.AbsoluteError, ...
                    abs(response.CandidateValue-expected), AbsTol=2e-15);
                test.verifySubstring(response.Properties.UserData.Scope, 'not global convergence');
            elseif strcmp(entry, 'vanDerPolExample')
                test.verifyFalse(ismember('AbsoluteError', restored.TransientDiagnostics.Properties.VariableNames));
            end
        end

        function explicitNoWriteAndResearchExportRespectTheDestination(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            target = fullfile(temporary.Folder, 'study');
            command = ['result = stageInheritanceExample(plot=false, ' ...
                'verbose=false);'];
            output = evalc(command);
            test.verifyEmpty(output);
            test.verifyFalse(isfolder(target));
            test.verifyEqual(result.Manifest.Status, 'DISABLED');
            written = stageInheritanceExample(plot=false, verbose=false, ...
                outputDirectory=target);
            test.verifyTrue(isfile(written.Manifest.ManifestFile));
            recovered = mdemat.utils.io.readTables(written.Manifest.ManifestFile);
            test.verifyEqual(recovered, written.Tables);
            test.verifyError(@() stageInheritanceExample(plot=false, verbose=false, ...
                outputDirectory=target), 'mdemat:io:FileExists');
            replaced = stageInheritanceExample(plot=false, verbose=false, ...
                outputDirectory=target, overwrite=true);
            test.verifyEqual(mdemat.utils.io.readTables(replaced.Manifest.ManifestFile), replaced.Tables);
        end
    end
end
