classdef TestFlowComposition < matlab.unittest.TestCase
    % Resource and shared-state contracts of composed numerical flows.
    methods (Test)
        function ownedNumericResourceDoesNotBecomeContinuation(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'owned-flow.bin');fid=-1;closed=0;
            factor=struct('Prepare',@prepare,'Advance',@addStep,'Release',@release);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()});
            test.verifyFalse(isfield(process,'Capture'));
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.1],process,stepSize=.1);
            test.verifyEqual(u,.1);test.verifyEqual(report.Status,'COMPLETED');
            test.verifyFalse(report.ContinuationAvailable);test.verifyEmpty(fieldnames(saved));
            test.verifyEqual(closed,1);test.verifyFalse(ismember(fid,openedFiles));
            function work=prepare(~,~,~,~)
                fid=fopen(file,'w');assert(fid>=0);work=fid;
            end
            function release(work)
                closed=closed+1;fclose(work);
            end
        end

        function unsafeCheckpointFailsBeforeAdvancingAndClosesResources(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fid=-1;closed=0;advances=0;checkpoints=0;
            factor=struct('Prepare',@prepare,'Advance',@advance,'Release',@release);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()});
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.1],process, ...
                stepSize=.1,checkpoint=@checkpoint,onFailure="return");
            test.verifyEqual(u,0);test.verifyEqual(report.Status,'FAILED');
            test.verifyEqual(report.Error.Identifier,'mdemat:execution:UnsupportedCheckpoint');
            test.verifyEqual(advances,0);test.verifyEqual(checkpoints,0);
            test.verifyFalse(report.ContinuationAvailable);test.verifyEmpty(fieldnames(saved));
            test.verifyEqual(closed,1);test.verifyFalse(ismember(fid,openedFiles));
            function work=prepare(~,~,~,~)
                fid=fopen(fullfile(temporary.Folder,'checkpoint-flow.bin'),'w');assert(fid>=0);work=fid;
            end
            function [value,work,info]=advance(~,value,ends,work)
                advances=advances+1;value=value+diff(ends);info=struct('Accepted',true);
            end
            function release(work)
                closed=closed+1;fclose(work);
            end
            function checkpoint(~)
                checkpoints=checkpoints+1;
            end
        end

        function explicitCaptureStoresIndependentMemoryAndReopensResources(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file=fullfile(temporary.Folder,'captured-flow.bin');closed=0;ids=[];
            factor=struct('Prepare',@prepare,'Advance',@advance, ...
                'Capture',@(work)ftell(work),'Release',@release);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()},method="lie");
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(u,.1);test.verifyEqual(report.Status,'PARTIAL');
            test.verifySize(saved,[1,1]);
            test.verifyTrue(report.ContinuationAvailable);test.verifyEqual(saved.MethodState{1},1);
            test.verifyEqual(closed,1);test.verifyFalse(any(ismember(ids,openedFiles)));
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,continuation=saved);
            test.verifyEqual(u,.2);test.verifyEqual(report.Status,'COMPLETED');
            test.verifyEqual(saved.MethodState{1},2);test.verifyEqual(closed,2);
            test.verifyFalse(any(ismember(ids,openedFiles)));
            function work=prepare(~,~,~,memory)
                if isempty(memory),memory=0;end
                work=fopen(file,'a');assert(work>=0);ids(end+1)=work;
                fseek(work,0,'eof');test.verifyEqual(ftell(work),memory);
            end
            function [value,work,info]=advance(~,value,ends,work)
                fwrite(work,uint8(1),'uint8');value=value+diff(ends);info=struct('Accepted',true);
            end
            function release(work)
                closed=closed+1;fclose(work);
            end
        end

        function declaredValueMemoryRemainsUsableAfterRelease(test)
            closed=0;released=[];
            factor=struct('Prepare',@prepare,'Advance',@advance, ...
                'WorkValueSafe',true,'Release',@release);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()},method="lie");
            [~,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifySize(saved,[1,1]);
            test.verifyTrue(report.ContinuationAvailable);test.verifyEqual(saved.MethodState{1},1);
            test.verifyEqual(closed,1);test.verifyEqual(released,1);
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,continuation=saved);
            test.verifyEqual(u,.2);test.verifyEqual(report.Status,'COMPLETED');
            test.verifyEqual(saved.MethodState{1},2);test.verifyEqual(closed,2);
            test.verifyEqual(released,[1,2]);
            function work=prepare(~,~,~,memory)
                work=memory;if isempty(work),work=0;end
            end
            function [value,work,info]=advance(~,value,ends,work)
                work=work+1;value=value+diff(ends);info=struct('Accepted',true);
            end
            function release(work)
                closed=closed+1;released(end+1)=work;
            end
        end

        function primitiveUnownedWorkRetainsImplicitCapture(test)
            factor=struct('Prepare',@(~,~,~,~)0,'Advance',@advance);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()});
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.1],process,stepSize=.1);
            test.verifyEqual(u,.1);test.verifyTrue(report.ContinuationAvailable);
            test.verifySize(saved,[1,1]);
            % Default Strang applies the first factor twice per macro step.
            test.verifyEqual(saved.MethodState,{2,[]});
            function [value,work,info]=advance(~,value,ends,work)
                work=work+1;value=value+diff(ends);info=struct('Accepted',true);
            end
        end

        function numericalExceptionClosesComposedResourceExactlyOnce(test)
            temporary=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fid=-1;closed=0;
            factor=struct('Prepare',@prepare,'Advance',@fail,'Release',@release);
            process=mdemat.common.splitting.composeFlows({factor,identityFlow()});
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.1],process, ...
                stepSize=.1,onFailure="return");
            test.verifyEqual(u,0);test.verifyEqual(report.Status,'FAILED');
            test.verifyEqual(report.Error.Identifier,'mdemat:test:ComposedResourceKernel');
            test.verifyFalse(report.ContinuationAvailable);test.verifyEmpty(fieldnames(saved));
            test.verifyEqual(closed,1);test.verifyFalse(ismember(fid,openedFiles));
            function work=prepare(~,~,~,~)
                fid=fopen(fullfile(temporary.Folder,'failed-flow.bin'),'w');assert(fid>=0);work=fid;
            end
            function [value,work,info]=fail(~,~,~,~) %#ok<STOUT>
                error('mdemat:test:ComposedResourceKernel','Deliberate numerical failure with an owned file.');
            end
            function release(work)
                closed=closed+1;fclose(work);
            end
        end

        function factorTerminalAndSharedStateHooksAreExplicitlyRejected(test)
            for name={'Finish','CaptureState','RestoreState'}
                factor=struct('Advance',@addStep);factor.(name{1})=@(value)value;
                test.verifyError(@()mdemat.common.splitting.composeFlows({factor}), ...
                    'mdemat:execution:InvalidProcess');
            end
        end

        function cellStateAndEmptyCellMemoryKeepOneScalarEnvelope(test)
            calls=0;initial={0,1};process=struct('Advance',@advance);
            [value,report,saved]=mdemat.common.execution.evolve([],initial,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(report.Status,'PARTIAL');test.verifySize(saved,[1,1]);
            test.verifyEqual(saved.State,value);test.verifySize(saved.State,[1,2]);
            test.verifyClass(saved.MethodState,'cell');test.verifySize(saved.MethodState,[0,1]);
            [value,report,saved]=mdemat.common.execution.evolve([],initial,[0,.2],process, ...
                stepSize=.1,continuation=saved);
            test.verifyEqual(report.Status,'COMPLETED');test.verifySize(saved,[1,1]);
            test.verifyEqual(value{1},.2);test.verifyEqual(value{2},.8,AbsTol=2e-16);
            test.verifyEqual(saved.State,value);test.verifySize(saved.MethodState,[0,1]);
            test.verifyEqual(calls,2);
            function [state,work,info]=advance(~,state,ends,work)
                calls=calls+1;
                if calls==2,test.verifyClass(work,'cell');test.verifySize(work,[0,1]);end
                state{1}=state{1}+diff(ends);state{2}=state{2}-diff(ends);
                work=cell(0,1);info=struct('Accepted',true);
            end
        end

        function terminalAndStateHooksBelongToTheWholeComposition(test)
            finishes=0;
            process=mdemat.common.splitting.composeFlows({struct('Advance',@addStep),identityFlow()});
            process.Finish=@finish;
            process.CaptureState=@(value)struct('Value',value);
            process.RestoreState=@(record)record.Value;
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,maxAcceptedSteps=1);
            test.verifyEqual(u,.1);test.verifyEqual(report.Status,'PARTIAL');
            test.verifySize(saved,[1,1]);
            test.verifyEqual(finishes,0);test.verifyEqual(saved.State.Value,.1);
            [u,report,saved]=mdemat.common.execution.evolve([],0,[0,.2],process, ...
                stepSize=.1,continuation=saved);
            test.verifyEqual(u,10.2,AbsTol=2e-15);test.verifyEqual(report.Status,'COMPLETED');
            test.verifyEqual(finishes,1);test.verifyEqual(saved.State.Value,.2);
            function [value,inner]=finish(~,value,~,inner)
                finishes=finishes+1;value=value+10;
            end
        end
    end
end

function [value,work,info]=addStep(~,value,ends,work)
value=value+diff(ends);info=struct('Accepted',true);
end

function factor=identityFlow()
factor=struct('Advance',@advance);
    function [value,work,info]=advance(~,value,~,work)
        info=struct('Accepted',true);
    end
end
