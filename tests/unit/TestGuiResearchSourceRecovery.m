classdef TestGuiResearchSourceRecovery < matlab.unittest.TestCase
    % Real source edits belong to an isolated owned copy, never the checkout.
    properties (Access=private)
        RecoveryReport (1,1) struct = struct()
    end
    methods (TestClassSetup)
        function checkAnOwnedCopyInOneFreshProcess(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            source=mdemat.utils.environment.toolboxRoot();
            destination=fullfile(temporary.Folder,'toolbox');copyfile(source,destination);
            fixture=fullfile(fileparts(mfilename('fullpath')),'fixtures','runtime','guiResearchSourceRecoveryFixture.m');
            copyfile(fixture,temporary.Folder);
            script=fullfile(temporary.Folder,'runResearchRecovery.m');
            output=fullfile(temporary.Folder,'research-recovery.mat');
            text="restoredefaultpath;"+newline+ ...
                "addpath('"+literal(destination)+"','-begin');"+newline+ ...
                "addpath('"+literal(temporary.Folder)+"');"+newline+ ...
                "report=guiResearchSourceRecoveryFixture('"+literal(destination)+"');"+newline+ ...
                "save('"+literal(output)+"','report','-v7');"+newline;
            writeBytes(script,unicode2native(char(text),'UTF-8'));
            executable=fullfile(matlabroot,'bin','matlab');
            if ispc,executable=fullfile(matlabroot,'bin','win64','MATLAB.exe');end
            test.assertTrue(isfile(executable),'The actual MATLAB executable is required for the owned child.');
            % Use the actual process rather than a waiting launcher, so the
            % timeout guard owns precisely the process it may terminate.
            launchArgs={executable,'-sd',temporary.Folder,'-batch',char("run('"+literal(script)+"')")};
            native=javaArray('java.lang.String',numel(launchArgs));
            for index=1:numel(launchArgs),native(index)=java.lang.String(launchArgs{index});end
            builder=java.lang.ProcessBuilder(native);builder.redirectErrorStream(true);
            preferences=fullfile(temporary.Folder,'preferences');mkdir(preferences);
            builder.environment().put(java.lang.String('MATLAB_PREFDIR'),java.lang.String(preferences));
            log=fullfile(temporary.Folder,'child.log');builder.redirectOutput(java.io.File(log));
            process=builder.start();guard=onCleanup(@()stopOwnedProcess(process));
            clock=tic;
            while process.isAlive()&&toc(clock)<180,pause(.1);end
            test.assertFalse(process.isAlive(),'The owned source-recovery process timed out.');
            test.assertEqual(process.exitValue(),0,fileread(log));
            test.assertTrue(isfile(output),fileread(log));
            data=load(output,'report');test.RecoveryReport=data.report;
            test.assertTrue(test.RecoveryReport.OnlyOwnedSourceEdited);
            test.assertTrue(test.RecoveryReport.SourceBytesRestored);
            clear guard
        end
    end
    methods (Test)
        function removingResearchHasOnlyOneVisibleRepairLocation(test)
            result=test.RecoveryReport.RemovedOption;
            test.assertTrue(result.Passed,result.Error);
            test.verifyTrue(result.AdvancedHasNoResearch);
            test.verifyTrue(result.OldOverrideRemainedVisible);
            test.verifyTrue(result.ResetIsSufficient);
            test.verifyTrue(result.NoExampleExecuted);
        end
        function repairedTextCanForceReconcileWithoutAnotherSourceEdit(test)
            result=test.RecoveryReport.PendingRepair;
            test.assertTrue(result.Passed,result.Error);
            test.verifyTrue(result.InvalidTextRetained);
            test.verifyTrue(result.NoSecondSourceChange);
            test.verifyTrue(result.NewOptionalRowVisibleAndOmitted);
            test.verifyTrue(result.UneditedDefaultFollowedOriginalDefinition);
            test.verifyTrue(result.ExplicitOverrideRetained);
            test.verifyTrue(result.NoExampleExecuted);
        end
    end
end
function text=literal(text)
text=replace(string(text),"'","''");
end
function writeBytes(file,bytes)
stream=fopen(file,'wb');assert(stream>=0,'mdemat:test:SourceFixture','Cannot create the owned child script.');
guard=onCleanup(@()fclose(stream));assert(fwrite(stream,bytes,'uint8')==numel(bytes));
end
function stopOwnedProcess(process)
if process.isAlive()
    process.destroyForcibly();process.waitFor(30,java.util.concurrent.TimeUnit.SECONDS);
end
end
