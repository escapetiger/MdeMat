classdef TestProgressObservation < matlab.unittest.TestCase
    % Passive scoped listeners never change numerical observation ownership.
    methods (Test)
        function silentMonitorPublishesOnlyWhileResourceIsOwned(test)
            records={};stamp=0;
            monitor=makeMonitor(@()stamp);
            resource=mdemat.utils.analyze.observeProgress(@collect);
            stamp=1;text=evalc('monitor.accepted(1,.25);');
            test.verifyEmpty(text);test.verifyNumElements(records,1);
            test.verifyEqual(records{1}.AcceptedStep,1);
            test.verifyEqual(records{1}.Progress,.25);
            resource=[]; %#ok<NASGU>
            stamp=2;monitor.accepted(2,.5);
            test.verifyNumElements(records,1);
            function collect(value),records{end+1}=value;end
        end
        function nestedScopesRetainIndependentLifetimes(test)
            outerCount=0;innerCount=0;stamp=0;
            monitor=makeMonitor(@()stamp);
            outer=mdemat.utils.analyze.observeProgress(@outerEvent);
            inner=mdemat.utils.analyze.observeProgress(@innerEvent);
            stamp=1;monitor.accepted(1,.25);
            test.verifyEqual([outerCount,innerCount],[1,1]);
            inner=[]; %#ok<NASGU>
            stamp=2;monitor.accepted(2,.5);
            test.verifyEqual([outerCount,innerCount],[2,1]);
            outer=[]; %#ok<NASGU>
            stamp=3;monitor.finish('COMPLETED');
            test.verifyEqual([outerCount,innerCount],[2,1]);
            function outerEvent(~),outerCount=outerCount+1;end
            function innerEvent(~),innerCount=innerCount+1;end
        end
        function exceptionalExitReleasesItsObservationResource(test)
            calls=0;monitor=makeMonitor(@()0);
            test.verifyError(@failingScope,'mdemat:test:ObservationScope');
            monitor.accepted(1,.5);test.verifyEqual(calls,0);
            function failingScope()
                resource=mdemat.utils.analyze.observeProgress(@collect); %#ok<NASGU>
                error('mdemat:test:ObservationScope','Deliberate scope exit.');
            end
            function collect(~),calls=calls+1;end
        end
        function failedListenerIsContainedAndDisabled(test)
            goodCount=0;badCount=0;stamp=0;
            good=mdemat.utils.analyze.observeProgress(@observe); %#ok<NASGU>
            bad=mdemat.utils.analyze.observeProgress(@fail); %#ok<NASGU>
            monitor=makeMonitor(@()stamp);
            stamp=1;monitor.accepted(1,.5);
            stamp=2;report=monitor.finish('COMPLETED');
            test.verifyEqual(goodCount,2);test.verifyEqual(badCount,1);
            test.verifyEqual(report.Status,'COMPLETED');
            test.verifyNotEmpty(report.ObservationErrors);
            errors=report.ObservationErrors;
            test.verifyTrue(any(strcmp({errors.Identifier},'mdemat:test:ObserverFailure')));
            good=[];bad=[]; %#ok<NASGU>
            function observe(~),goodCount=goodCount+1;end
            function fail(~)
                badCount=badCount+1;
                error('mdemat:test:ObserverFailure','A display failure cannot fail numerical work.');
            end
        end
        function recursiveBroadcastDoesNotRecursivelyDispatchListeners(test)
            calls=0;stamp=0;
            first=makeMonitor(@()stamp);second=makeMonitor(@()stamp);
            resource=mdemat.utils.analyze.observeProgress(@observe); %#ok<NASGU>
            stamp=1;first.accepted(1,.25);
            test.verifyEqual(calls,1);
            secondReport=second.snapshot();
            test.verifyEqual(secondReport.AcceptedStep,1);
            stamp=2;second.accepted(2,.5);
            test.verifyEqual(calls,2);
            resource=[]; %#ok<NASGU>
            function observe(~)
                calls=calls+1;
                if calls==1,second.accepted(1,.25);end
            end
        end
        function listenerCannotMutateItsActiveMonitor(test)
            stamp=0;monitor=makeMonitor(@()stamp);
            resource=mdemat.utils.analyze.observeProgress(@(~)monitor.reset()); %#ok<NASGU>
            stamp=1;monitor.accepted(1,.5);
            report=monitor.snapshot();
            test.verifyEqual(report.AcceptedStep,1);
            test.verifyTrue(any(strcmp({report.ObservationErrors.Identifier}, ...
                'mdemat:execution:RuntimeBusy')));
            resource=[]; %#ok<NASGU>
        end
        function listenersCanReleaseTheirOwnAndAnotherScopeDuringPublication(test)
            calls=zeros(1,2);monitor=makeMonitor(@()0);
            first=mdemat.utils.analyze.observeProgress(@releaseBoth);
            second=mdemat.utils.analyze.observeProgress(@observeSecond);
            monitor.accepted(1,.25);
            test.verifyEqual(calls,[1,0]);
            monitor.accepted(2,.5);report=monitor.finish('COMPLETED');
            test.verifyEqual(calls,[1,0]);test.verifyEmpty(report.ObservationErrors);
            first=[];second=[]; %#ok<NASGU>
            function releaseBoth(~)
                calls(1)=calls(1)+1;first=[];second=[];
            end
            function observeSecond(~),calls(2)=calls(2)+1;end
        end
        function invalidObserversAreRejectedBeforeRegistration(test)
            test.verifyError(@()mdemat.utils.analyze.observeProgress([]), ...
                'mdemat:analyze:ProgressObserver');
            test.verifyError(@()mdemat.utils.analyze.observeProgress(1), ...
                'mdemat:analyze:ProgressObserver');
        end
    end
end
function monitor=makeMonitor(clock)
monitor=mdemat.utils.analyze.ProgressMonitor( ...
    struct('Level',0,'UpdateInterval',0,'MemoryEnabled',false), ...
    initialTime=0,finalTime=1,clock=clock);
end
