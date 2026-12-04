classdef TestTestRunnerContracts < matlab.unittest.TestCase
    methods (Test)
        function syntaxErrorsCannotSilentlyShrinkTheSuite(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            [~,token]=fileparts(tempname);name=['TestInvalidDiscovery_',token];
            file=fullfile(root,'tests','unit',[name,'.m']);
            guard=onCleanup(@()deleteIfPresent(file));
            stream=fopen(file,'w');
            assert(stream>=0,'mdemat:test:DiscoveryFixture','Cannot create isolated discovery fixture.');
            fprintf(stream,'classdef %s < matlab.unittest.TestCase\nmethods(Test)\nfunction broken(=)\nend\nend\nend\n',name);
            fclose(stream);
            [results,report]=runTests(Pattern="^TestFiniteDifferences/",FailOnFailure=false);
            test.verifyEmpty(results);test.verifyEqual(report.status,'SETUP_OR_RUN_FAILED');
            test.verifyTrue(isfield(report,'primaryError'));
            test.verifySubstring(report.primaryError.Message,name);
            test.verifyEqual(report.passed,0);
            clear guard
            test.verifyFalse(isfile(file));
        end
        function focusedEvidenceCannotMasqueradeAsAFullRun(test)
            root=fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            file=[tempname,'.json'];guard=onCleanup(@()deleteIfPresent(file));
            before=path;
            [results,report]=runTests(Pattern="^TestFiniteDifferences/",OutputFile=file,FailOnFailure=false);
            test.verifyTrue(all([results.Passed]));test.verifyEqual(numel(results),3);
            test.verifyEqual(report.status,'PASSED');
            test.verifyGreaterThan(numel(report.discovered),numel(report.selected));
            test.verifyEqual(report.selected,report.executed);
            test.verifyNotEmpty(report.sourceIdentity.Fingerprint);
            saved=jsondecode(fileread(file));
            test.verifyEqual(saved.pattern,'^TestFiniteDifferences/');
            test.verifyEqual(saved.root,root);
            test.verifyEqual(path,before);
        end
        function evidenceFailurePreservesCompletedResults(test)
            folder=tempname;mkdir(folder);guard=onCleanup(@()rmdir(folder,'s'));
            [results,report]=runTests(Pattern="^TestFiniteDifferences/",OutputFile=folder,FailOnFailure=false);
            test.verifyEqual(numel(results),3);test.verifyTrue(all([results.Passed]));
            test.verifyEqual(report.failed,0);test.verifyEqual(report.incomplete,0);
            test.verifyEqual(report.status,'FAILED');test.verifyNotEmpty(report.evidenceErrors);
            test.verifyEqual(report.evidenceErrors(end).Phase,'JSON');
        end
    end
end
function deleteIfPresent(file)
if isfile(file),delete(file);end
end
