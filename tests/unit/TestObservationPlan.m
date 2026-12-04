classdef TestObservationPlan < matlab.unittest.TestCase
    % A display schedule samples the clock; it never chooses numerical steps.
    properties (Access=private)
        FixedReferenceSeen = false(1,0)
    end
    methods (Test)
        function emptyOptionsHaveNoInventedTimeInterval(test)
            plan=mdemat.application.experiment.observationPlan(struct());
            test.verifyEqual(plan.Mode,"realtime");test.verifyEqual(plan.Selection,"continuous");
            test.verifyFalse(plan.HasTime);test.verifyEmpty(plan.Interval);
            test.verifyEmpty(plan.RequestedTimes);test.verifyEqual(plan.NodeCount,0);
        end
        function fixedIntervalIncludesInitialAndFinalEndpoints(test)
            options=struct('finalTime',1,'plotInterval',.3,'plotTimes',[]);
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.Interval,[0,1]);test.verifyEqual(plan.Selection,"interval");
            test.verifyEqual(plan.RequestedTimes,[0,.3,.6,.9,1],'AbsTol',2*eps);
            test.verifyEqual(plan.RequestedTimes(end),1);test.verifyEmpty(plan.UnreachedTimes);
            test.verifyEqual(plan.Mode,"timeNodes");test.verifyEqual(plan.NodeCount,5);
            options.plotInterval=2;
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.RequestedTimes,[0,1]);
            options.finalTime=0;
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.RequestedTimes,0);test.verifyEqual(plan.NodeCount,1);
        end
        function floatingPointEndpointIsIncludedOnce(test)
            options=struct('finalTime',.3,'plotInterval',.1);
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyNumElements(plan.RequestedTimes,4);
            test.verifyEqual(plan.RequestedTimes(end),options.finalTime);
            test.verifyGreaterThan(diff(plan.RequestedTimes),0);
            % A time unit far below eps(1) must not collapse positive nodes.
            options.finalTime=1e-20;options.plotInterval=3e-21;
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.RequestedTimes,[0,3e-21,6e-21,9e-21,1e-20],'AbsTol',4*eps(1e-20));
            test.verifyGreaterThan(diff(plan.RequestedTimes),0);
            options.finalTime=realmax;options.plotInterval=realmax/3;
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyTrue(all(isfinite(plan.RequestedTimes)));
            test.verifyEqual(plan.RequestedTimes(end),realmax);
            options.finalTime=realmin*eps;options.plotInterval=1;
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.RequestedTimes,[0,options.finalTime]);
        end
        function explicitUnreachedNodesDoNotExtendTheSimulation(test)
            options=struct('finalTime',.2,'plotTimes',[0,.1,.3],'plotInterval',[]);
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.Selection,"times");test.verifyEqual(plan.Interval,[0,.2]);
            test.verifyEqual(plan.RequestedTimes,options.plotTimes);
            test.verifyEqual(plan.UnreachedTimes,.3);
            test.verifyEqual(options.finalTime,.2);
        end
        function incompatibleSchedulesAndInvalidIntervalsAreRejected(test)
            test.verifyError(@()mdemat.application.experiment.observationPlan( ...
                struct('finalTime',1,'plotTimes',.5,'plotInterval',.1)), ...
                'mdemat:example:ObservationConflict');
            for spacing={0,-1,NaN,Inf,[1,2],1+1i}
                options=struct('finalTime',1,'plotInterval',spacing{1});
                test.verifyError(@()mdemat.application.experiment.observationPlan(options), ...
                    'mdemat:example:PlotTimes');
            end
            test.verifyError(@()mdemat.application.experiment.observationPlan(struct('plotInterval',.1)), ...
                'mdemat:example:PlotTimes');
        end
        function retainedFrameLimitIsCheckedBeforeAllocatingTheNodes(test)
            test.verifyError(@()mdemat.application.experiment.observationPlan( ...
                struct('finalTime',1,'plotInterval',realmin)), ...
                'mdemat:example:ObservationLimit');
            test.verifyError(@()mdemat.application.experiment.observationPlan( ...
                struct('finalTime',1,'plotInterval',1/512)), ...
                'mdemat:example:ObservationLimit');
            options=struct('finalTime',1,'plotInterval',1/511);
            plan=mdemat.application.experiment.observationPlan(options);
            test.verifyEqual(plan.NodeCount,512);test.verifyEqual(plan.RequestedTimes(end),1);
        end
        function intervalAndExplicitNodesGiveTheSameAcceptedNumericalResult(test)
            options=struct('plot',false,'resolution',4,'finalTime',.02,'dt',.01, ...
                'plotTimes',[],'plotInterval',.005);
            first=owner(options);test.addTeardown(@()delete(first));
            options.plotTimes=[0,.005,.01,.015,.02];options.plotInterval=[];
            second=owner(options);test.addTeardown(@()delete(second));
            result=first.run();reference=second.run();
            test.assertEqual(first.State,"COMPLETED");test.assertEqual(second.State,"COMPLETED");
            test.verifyEqual(result.Solution.Values,reference.Solution.Values);
            test.verifyEqual(result.Solution.Time,reference.Solution.Time);
            test.verifyEqual(result.Solution.Grid.Vertices,reference.Solution.Grid.Vertices);
            test.verifyEqual(result.Solution.Periodic,reference.Solution.Periodic);
            test.verifyEqual(first.ObservationReport.AcceptedSteps,second.ObservationReport.AcceptedSteps);
            test.verifyEqual(first.FrameCaptureReport.RequestedTimes,options.plotTimes);
            test.verifyEqual([first.FrameCaptureReport.Records.ObservationTime],options.plotTimes,'AbsTol',3e-15);
            firstRecords=first.FrameCaptureReport.Records;secondRecords=second.FrameCaptureReport.Records;
            for field=["AcceptedTime","ObservationTime","Interpolation","SourceTimes","Fraction"]
                test.verifyEqual({firstRecords.(field)},{secondRecords.(field)});
            end
            test.verifyEmpty(first.ObservationErrors);
        end
        function zeroClockDoesNotConsumePositiveFuturePlotOrCheckpointTimes(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            config=struct('advection',0,'ic',@(X)ones(1,size(X,2)), ...
                'dt',.1,'cfl',[],'tFinal',0,'verbose',0, ...
                'ckptDir',folder.Folder,'ckptTimeStamps',1e-16);
            scheme=mdemat.application.hyperbolic.UwdgScheme(config=config);
            session=mdemat.utils.visual.Visualizer(visible="off");
            test.addTeardown(@()session.finalize(force=true));
            scheme.setObserver('visualizer',session);
            scheme.setObservation('plot',struct('PointsPerDimension',2, ...
                'Components',struct('U',1),'Modes',{{'1d'}},'Times',1e-16));
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            [~,report]=scheme.run(mdemat.custom.execution.SpatialState(space));
            test.verifyEqual(scheme.TDisc.Time.Now,0);test.verifyFalse(scheme.ShouldCheckpointing);
            test.verifyEmpty(fieldnames(session.FigureHandles));
            test.verifyEmpty(report.CheckpointSchedule.WrittenTimes);
            test.verifyEmpty(report.CheckpointSchedule.MissedTimes);
            test.verifyEmpty(dir(fullfile(folder.Folder,'*.mat')));
        end
        function aTerminalNumericalReferenceIsNotBorrowedByAnEarlierObservation(test)
            config=struct('advection',0,'ic',@(X)ones(1,size(X,2)), ...
                'dt',.01,'cfl',[],'tFinal',.02,'verbose',0);
            scheme=mdemat.application.hyperbolic.UwdgScheme(config=config);
            panel=struct('Mode','1d','Field','U','ComponentId',1, ...
                'DatasetIds',["NUMERIC","REF"],'RenderFn',@(axes,group)test.captureReference(axes,group));
            layout=struct('Name','referenceTime','Size',[1,1],'Panels',panel);
            session=mdemat.utils.visual.Visualizer(layout,visible="off");
            test.addTeardown(@()session.finalize(force=true));scheme.setObserver('visualizer',session);
            fixed=struct('Type','fixed','Time',.02,'Data',struct( ...
                'U',mdemat.data.sample.fieldSamples([7,7],axes={[0,1]})));
            scheme.setObservation('plot',struct('PointsPerDimension',2, ...
                'Components',struct('U',1),'Modes',{{'1d'}},'Times',[.005,.015,.02], ...
                'DatasetTypes',struct('NUMERIC','numeric','REF','fixed'), ...
                'FixedData',struct('REF',fixed)));
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            [~,report]=scheme.run(mdemat.custom.execution.SpatialState(space));
            test.verifyEqual(scheme.TDisc.Time.Now,.02);
            test.verifyEqual(test.FixedReferenceSeen,[false,false,true]);
            test.verifyEqual(report.Time,.02);
        end
    end
    methods (Access=private)
        function handles=captureReference(test,targetAxes,group)
            test.FixedReferenceSeen(end+1)=isfield(group,'REF');
            handles=plot(targetAxes,[0,1],[0,0]);
        end
    end
end

function run=owner(options)
run=mdemat.application.experiment.ExperimentRun( ...
    mdemat.application.experiment.validateRequest("heatExample",options));
end
