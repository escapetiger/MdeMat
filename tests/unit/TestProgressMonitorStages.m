classdef TestProgressMonitorStages < matlab.unittest.TestCase
    methods (TestClassSetup)
        function runtimeFixture(test)
            folder=fileparts(mfilename('fullpath'));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(folder,'fixtures','runtime')));
        end
    end
    methods (Test)
        function actualStagesRunAfterConstructionAndFreezeValues(test)
            stamp=0;
            obj=ProgressMonitorProbe(struct('Level',1,'UpdateInterval',0,'MemoryInterval',0), ...
                initialTime=0,finalTime=1,clock=@readClock);
            test.verifyEqual([obj.SampleCalls,obj.WriteCalls,obj.ViewCalls],[0,0,0]);
            obj.phase('Work',true);stamp=1;obj.accepted(1,.5);
            report=obj.finish('PARTIAL');
            test.verifyGreaterThan(obj.SampleCalls,0);test.verifyGreaterThan(obj.WriteCalls,0);
            test.verifyGreaterThan(obj.ViewCalls,0);test.verifyEqual(report.ProbeClass,class(obj));
            test.verifyEqual(report.Memory.FirstAvailableBytes,321);
            test.verifyEqual(report.AcceptedStep,1);test.verifyEqual(report.Time,.5);
            test.verifyEqual(report.Progress,.5);test.verifyFalse(report.Memory.PeakMeasured);
            test.verifyEqual(obj.finish('COMPLETED'),report);test.verifyEqual(obj.snapshot(),report);
            report.AcceptedStep=100;test.verifyEqual(obj.snapshot().AcceptedStep,1);
            function value=readClock(),value=stamp;end
        end
        function clockFailureCannotPublishOrPoisonAnAcceptedPoint(test)
            stamp=0;
            obj=mdemat.utils.analyze.ProgressMonitor(struct('Level',0,'MemoryEnabled',false),clock=@readClock);
            before=obj.snapshot();stamp=NaN;
            test.verifyError(@()obj.accepted(1,1),'mdemat:execution:Clock');
            test.verifyError(@()obj.phase('Work'),'mdemat:execution:Clock');
            test.verifyError(@()obj.finish('FAILED'),'mdemat:execution:Clock');
            stamp=0;test.verifyEqual(obj.snapshot(),before);test.verifyTrue(obj.IsFresh);
            test.verifyEqual(obj.finish('COMPLETED').Status,'COMPLETED');
            function value=readClock(),value=stamp;end
        end
        function observerCannotMutateItsActiveMonitor(test)
            obj=[];calls=0;
            settings=struct('Level',0,'MemoryEnabled',false,'UpdateInterval',0,'Callback',@observe);
            obj=mdemat.utils.analyze.ProgressMonitor(settings,clock=@()0);
            obj.phase('Work',true);obj.accepted(1,1);report=obj.finish('COMPLETED');
            test.verifyEqual(calls,1);test.verifyEqual(report.AcceptedStep,1);test.verifyEqual(report.Time,1);
            test.verifyEqual(report.ObservationErrors(1).Identifier,'mdemat:execution:RuntimeBusy');
            test.verifyEqual(report.ObserverStatus,'FAILED');
            function observe(~)
                calls=calls+1;
                snapshot=obj.snapshot();test.verifyEqual(snapshot.AcceptedStep,0);
                obj.accepted(99,99);
            end
        end
        function decorationCannotRewriteAcceptedObservations(test)
            obj=ProgressMonitorProbe(struct('Level',0,'MemoryEnabled',false),clock=@()0);
            obj.accepted(1,1);obj.CorruptObservation=true;
            report=obj.finish('COMPLETED');
            test.verifyEqual(report.AcceptedStep,1);test.verifyEqual(report.ObserverStatus,'FAILED');
            test.verifyEqual(report.ObservationErrors(end).Identifier,'mdemat:execution:RuntimeReport');
            test.verifyEqual(obj.snapshot(),report);
        end
        function actualCommonConsumerRetainsTheSelectedMonitor(test)
            obj=ProgressMonitorProbe(struct('Level',1,'MemoryInterval',0,'UpdateInterval',0),clock=@()0);
            algorithm=struct('Solve',@solve);
            [value,report]=mdemat.common.execution.solve(7,algorithm,runtime=obj);
            test.verifyEqual(value,14);test.verifyTrue(obj.IsFinished);
            test.verifyEqual(report.Runtime.ProbeClass,class(obj));
            test.verifyGreaterThan(obj.SampleCalls,0);test.verifyGreaterThan(obj.WriteCalls,0);
            test.verifyError(@()mdemat.common.execution.solve(7,algorithm,runtime=obj), ...
                'mdemat:execution:RuntimeAlreadyUsed');
            obj.reset();test.verifyTrue(obj.IsFresh);
            test.verifyEqual(mdemat.common.execution.solve(7,algorithm,runtime=obj),14);
            function [value,inner]=solve(problem,~),value=2*problem;inner=struct();end
        end
        function runFamilyDecoratesTheSameOwnerAndKeepsBindings(test)
            obj=RunProgressMonitorProbe(struct('Level',0,'MemoryInterval',0,'UpdateInterval',0), ...
                scheme="test-scheme",integrator="test-integrator",clock=@()0);
            obj.phase('Initialization',true);obj.bindTime(0,1);
            obj.accepted(1,.25);report=obj.finish('PARTIAL');
            test.verifyGreaterThan(obj.SampleCalls,0);test.verifyEqual(report.Schema,'MdeMat.runReport');
            test.verifyEqual(report.Scheme,'test-scheme');test.verifyEqual(report.Integrator,'test-integrator');
            test.verifyEqual(report.Specialization,class(obj));test.verifyEqual(report.Time,.25);
            obj.reset();obj.bindTime(2,3);test.verifyEqual(obj.snapshot().InitialTime,2);
        end
        function bindingsAndPolicyValidationRemainExplicit(test)
            obj=mdemat.utils.analyze.ProgressMonitor(struct('MemoryEnabled',false),initialTime=0,finalTime=1);
            test.verifyError(@()obj.bindRun(["Work","Reporting","Other"],"Work",[0,2]), ...
                'mdemat:execution:RuntimeTimeBinding');
            test.verifyTrue(obj.IsFresh);
            test.verifyFalse(mdemat.utils.analyze.hasProgress(struct()));
            test.verifyTrue(mdemat.utils.analyze.hasProgress(obj));
            test.verifyError(@()mdemat.utils.analyze.hasProgress({obj}),'mdemat:execution:InvalidProgress');
            factory=mdemat.utils.analyze.progressTracker(struct('MemoryEnabled',false));
            test.verifyClass(factory,'mdemat.utils.analyze.ProgressMonitor');
            run=mdemat.custom.execution.runtimeReport(struct('MemoryEnabled',false));
            test.verifyClass(run,'mdemat.custom.execution.RunProgressMonitor');
        end
        function suppliedRunMonitorIsNotRebuiltOrWrapped(test)
            calls=0;
            obj=RunProgressMonitorProbe(struct('Level',0,'MemoryEnabled',false,'Callback',@observe),clock=@()0);
            actual=mdemat.custom.execution.runtimeReport(obj,scheme="owner",integrator="method");
            test.verifyTrue(actual==obj);test.verifyEqual(actual.Scheme,"owner");
            actual.phase('Integration',true);actual.accepted(1,1);report=actual.finish('COMPLETED');
            test.verifyGreaterThan(calls,0);test.verifyEqual(report.Specialization,class(obj));
            policy=actual.settings();test.verifyEmpty(policy.Callback);policy.Level=2;
            test.verifyEqual(actual.settings().Level,0);
            test.verifyError(@()mdemat.custom.execution.runtimeReport(obj), ...
                'mdemat:execution:RuntimeAlreadyUsed');
            obj.reset();
            test.verifyError(@()mdemat.custom.execution.runtimeReport(obj,scheme="foreign"), ...
                'mdemat:execution:RuntimeIdentity');
            test.verifyTrue(obj.IsFresh);
            function observe(~),calls=calls+1;end
        end
        function computeRetainsGenericAndRunMonitorsForKnownAndUnknownTime(test)
            for family=1:2
                for known=[false,true]
                    calls=0;policy=struct('Level',0,'UpdateInterval',0,'MemoryInterval',0,'Callback',@observe);
                    timeArgs={};if known,timeArgs={'initialTime',0,'finalTime',.2};end
                    if family==1,monitor=ProgressMonitorProbe(policy,timeArgs{:});
                    else,monitor=RunProgressMonitorProbe(policy,timeArgs{:});end
                    scheme=RuntimeSchemeProbe(struct('verbose',0,'nDims',1,'tFinal',.2,'dt',.1,'tOdeIntName','be'));
                    space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],1), ...
                        mdemat.common.fem.orthotopeExpansion(1,0));
                    result=mdemat.custom.execution.compute(scheme,mdemat.custom.execution.SpatialState(space),runtime=monitor);
                    test.verifyTrue(monitor.IsFinished);test.verifyGreaterThan(monitor.SampleCalls,0);
                    test.verifyGreaterThan(calls,0);test.verifyEqual(result.execution.runtime.AcceptedStep,2);
                    test.verifyEqual(result.execution.runtime.Time,.2,'AbsTol',eps);
                    test.verifyEqual(result.state.Dofs.U,(1/1.1)^2,'AbsTol',3e-14);
                    if family==1,test.verifyEqual(result.execution.runtime.ProbeClass,class(monitor));
                    else,test.verifyEqual(result.execution.runtime.Specialization,class(monitor));end
                end
            end
            function observe(~),calls=calls+1;end
        end
        function initializedTimeCannotChangeTheDeclaredObserverInterval(test)
            monitor=ProgressMonitorProbe(struct('Level',0,'MemoryEnabled',false),initialTime=0,finalTime=.3);
            scheme=RuntimeSchemeProbe(struct('verbose',0,'nDims',1,'tFinal',.2,'dt',.1,'tOdeIntName','be'));
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],1), ...
                mdemat.common.fem.orthotopeExpansion(1,0));
            test.verifyError(@()mdemat.custom.execution.compute(scheme,mdemat.custom.execution.SpatialState(space),runtime=monitor), ...
                'mdemat:execution:RuntimeTimeBinding');
            test.verifyEqual(monitor.interval(),[0,.3]);test.verifyEqual(monitor.snapshot().AcceptedStep,0);
            test.verifyTrue(monitor.IsFinished);
        end
    end
end
