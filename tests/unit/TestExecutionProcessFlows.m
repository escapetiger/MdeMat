classdef TestExecutionProcessFlows < matlab.unittest.TestCase
    methods (Test)
        function noncommutingLieAndStrangHaveTheirOwnOrders(test)
            A=[0,1;-2,0];B=[-1,0;1,-3];initial=[1;2];
            flows={struct('Advance',@first),struct('Advance',@second)};
            for method=["lie","strang"]
                process=mdemat.common.splitting.composeFlows(flows,method=method);
                errors=zeros(1,3);
                for k=1:3
                    u=mdemat.common.execution.evolve([],initial,[0,1],process,stepSize=2^(-k-3));
                    errors(k)=norm(u-expm(A+B)*initial);
                end
                order=log2(errors(1:end-1)./errors(2:end));
                if method=="lie",test.verifyGreaterThan(min(order),.9);
                else,test.verifyGreaterThan(min(order),1.9);end
            end
            function [v,w,info]=first(~,v,ends,w)
                v=expm(diff(ends)*A)*v;info=struct('Accepted',true);
            end
            function [v,w,info]=second(~,v,ends,w)
                v=expm(diff(ends)*B)*v;info=struct('Accepted',true);
            end
        end

        function nonautonomousSubflowsUseDeclaredEpochs(test)
            epochs=zeros(0,3);flows={struct('Advance',@first),struct('Advance',@second)};
            process=mdemat.common.splitting.composeFlows(flows);
            [u,r]=mdemat.common.execution.evolve([],0,[2,3],process,stepSize=1);
            test.verifyEqual(u,8);test.verifyEqual(r.AcceptedSteps,1);
            test.verifyEqual(epochs,[1,2,2.5;2,2,3;1,2.5,3]);
            function [v,w,info]=first(~,v,ends,w)
                epochs(end+1,:)=[1,ends];v=v+diff(ends.^2);info=struct('Accepted',true);
            end
            function [v,w,info]=second(~,v,ends,w)
                epochs(end+1,:)=[2,ends];v=v+3*diff(ends);info=struct('Accepted',true);
            end
        end

        function studyRetainsFailedCasesAndTheirOriginalError(test)
            [values,table,report]=mdemat.common.execution.runStudy({1,2,3},@run, ...
                onFailure="continue",assess=@assess,summary=@summarize);
            test.verifyEqual(values{1},1);test.verifyEmpty(values{2});test.verifyEqual(values{3},9);
            test.verifyEqual(report.Status,'FAILED');test.verifyEqual(report.CompletedCases,2);
            test.verifyEqual(report.Cases(2).Error.Identifier,'mdemat:test:Case');
            test.verifyEqual(table,[1,9]);
            function [u,r]=run(value,~)
                if value==2,error('mdemat:test:Case','Deliberate case failure.');end
                u=value^2;r=struct('Status','COMPLETED');
            end
            function observation=assess(~,value,~,~)
                observation=struct('Value',value);
            end
            function result=summarize(observations)
                result=[];
                for k=1:numel(observations)
                    if ~isempty(observations{k}),result(end+1)=observations{k}.Value;end
                end
            end
        end

        function releaseRunsOnceAndCannotHideTheKernelFailure(test)
            calls=0;
            algorithm=struct('Solve',@fail,'Release',@release);
            [~,report]=mdemat.common.execution.solve([],algorithm,onFailure="return");
            test.verifyEqual(calls,1);test.verifyEqual(report.Status,'FAILED');
            test.verifyEqual(report.Error.Identifier,'mdemat:test:Kernel');
            function [u,r]=fail(~,~) %#ok<STOUT>
                error('mdemat:test:Kernel','Original numerical failure.');
            end
            function release(~)
                calls=calls+1;error('mdemat:test:Release','Secondary release failure.');
            end
        end
    end
end
