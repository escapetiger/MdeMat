classdef TestExecutionProcessResources < matlab.unittest.TestCase
    methods (Test)
        function releaseUsesTheLatestCommittedWorkExactlyOnce(test)
            calls=0;releasedCount=-1;
            stepper=struct('Prepare',@(~,~,~,~)0,'Advance',@advance,'Release',@release);
            [u,r]=mdemat.common.execution.evolve([],0,[0,.3],stepper,stepSize=.1);
            test.verifyEqual(u,.3);test.verifyEqual(r.Status,'COMPLETED');
            test.verifyEqual(calls,1);test.verifyEqual(releasedCount,3);
            function [value,work,info]=advance(~,value,ends,work)
                value=value+diff(ends);work=work+1;info=struct('Accepted',true);
            end
            function release(work)
                calls=calls+1;releasedCount=work;
            end
        end
        function realFileResourceClosesWithoutReplacingTheNumericalFailure(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'lease.txt');fid=-1;closed=0;
            stepper=struct('Prepare',@prepare,'Advance',@fail,'Release',@release);
            [~,report]=mdemat.common.execution.evolve([],0,[0,.1],stepper, ...
                stepSize=.1,onFailure="return");
            test.verifyEqual(report.Status,'FAILED');
            test.verifyEqual(report.Error.Identifier,'mdemat:test:ResourceKernel');
            test.verifyEqual(closed,1);test.verifyFalse(ismember(fid,openedFiles));
            test.verifyEqual(report.Error.Causes{1}.Identifier,'mdemat:test:ResourceRelease');
            function work=prepare(~,~,~,~)
                fid=fopen(file,'w');assert(fid>=0);work=fid;
            end
            function [value,work,info]=fail(~,~,~,~)
                error('mdemat:test:ResourceKernel','Original numerical failure with an owned open file.');
            end
            function release(work)
                closed=closed+1;fclose(work);
                error('mdemat:test:ResourceRelease','Cleanup failed after closing its owned file.');
            end
        end
        function numericResourceIdentifiersNeedExplicitCapture(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fid=-1;
            stepper=struct('Prepare',@prepare,'Advance',@advance,'Release',@(w)fclose(w));
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,.1],stepper,stepSize=.1);
            test.verifyEqual(u,.1);test.verifyEqual(r.Status,'COMPLETED');
            test.verifyFalse(r.ContinuationAvailable);test.verifyEmpty(fieldnames(c));
            test.verifyFalse(ismember(fid,openedFiles));
            function work=prepare(~,~,~,~)
                fid=fopen(fullfile(temporary.Folder,'numeric-resource.txt'),'w');assert(fid>=0);work=fid;
            end
            function [value,work,info]=advance(~,value,ends,work)
                value=value+diff(ends);info=struct('Accepted',true);
            end
        end
        function continuationContainsMemoryInsteadOfAnOwnedFile(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'continuation.txt');closed=0;ids=[];
            stepper=struct('Prepare',@prepare,'Advance',@advance, ...
                'Capture',@(w)w.Count,'Release',@release);
            [~,r,c]=mdemat.common.execution.evolve([],0,[0,.2],stepper, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(c.MethodState,1);
            test.verifyEqual(closed,1);test.verifyFalse(any(ismember(ids,openedFiles)));
            [u,r,c]=mdemat.common.execution.evolve([],0,[0,.2],stepper, ...
                stepSize=.1,continuation=c);
            test.verifyEqual(u,.2);test.verifyEqual(r.Status,'COMPLETED');
            test.verifyEqual(c.MethodState,2);test.verifyEqual(closed,2);
            test.verifyFalse(any(ismember(ids,openedFiles)));
            function work=prepare(~,~,~,saved)
                if isempty(saved),saved=0;end
                fid=fopen(file,'a');assert(fid>=0);ids(end+1)=fid;
                work=struct('File',fid,'Count',saved);
            end
            function [value,work,info]=advance(~,value,ends,work)
                fprintf(work.File,'accepted\n');work.Count=work.Count+1;
                value=value+diff(ends);info=struct('Accepted',true);
            end
            function release(work)
                closed=closed+1;fclose(work.File);
            end
        end
    end
end
