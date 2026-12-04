classdef TestScientificCaptureReport < matlab.unittest.TestCase
    % Observation reports distinguish requested nodes from real endpoints.
    methods (Test)
        function aStoppedObservationReportsRealTimesAndUnreachedNodes(test)
            capture=measuredCapture();result=measuredResult(capture);before=result.Solution;
            report=mdemat.application.experiment.scientificReport(result);
            test.verifyEqual(report.Status,"PARTIAL");test.verifyEqual(report.AcceptedTime,.02);
            test.verifyEqual(report.DisplayCapture.RequestedTimes,[0,.01,.015,.03,.04]);
            test.verifyEqual([report.DisplayCapture.Records.AcceptedTime],[.012,.02]);
            test.verifyEqual(report.DisplayCapture.Records(1).RequestedTimes,[0,.01]);
            test.verifyEqual(report.DisplayCapture.UnreachedTimes,[.03,.04]);
            test.verifyFalse(report.DisplayCapture.AllObservedNodesRetained);
            test.verifyFalse(report.DisplayCapture.SummaryTruncated);
            test.verifyEqual(result.Solution,before);
        end
        function explicitRetentionFailureIsKeptWithoutRawFramesOrCallbacks(test)
            capture=measuredCapture();capture.RetentionLimitReached=true;
            capture.RetentionError="Requested observations exceeded the retained-packet memory budget.";
            capture.Callback=@mustNotRun;capture.Frames={@mustNotRun};
            [capture.Records.Cache]=deal(@mustNotRun);
            result=measuredResult(capture);result.Details.DisplayFrames={@mustNotRun};
            result.Details.WidgetCache=@mustNotRun;
            report=mdemat.application.experiment.scientificReport(result);
            test.verifyTrue(report.DisplayCapture.RetentionLimitReached);
            test.verifyEqual(report.DisplayCapture.RetentionError,capture.RetentionError);
            test.verifyEqual(report.DisplayCapture.MaximumBytes,128*1024^2);
            test.verifyEqual(report.DisplayCapture.RetainedBytes,9216);
            test.verifyFalse(any(isfield(report.DisplayCapture,{'Frames','Callback','WidgetCache'})));
            test.verifyFalse(isfield(report.DisplayCapture.Records,'Cache'));
            test.verifyTrue(mdemat.utils.base.isPlainValue(report));
            test.verifyFalse(isfield(report,'AcceptedResult'));test.verifyFalse(isfield(report,'Details'));
        end
        function theActualObservationOverridesAnOlderSavedCaptureSummary(test)
            capture=measuredCapture();result=measuredResult(capture);
            newer=capture;newer.CapturedFrameCount=1;newer.Records=newer.Records(1);
            newer.UnreachedTimes=[.015,.03,.04];newer.RetainedBytes=4096;
            observation=struct('Time',.012,'Status',"PARTIAL", ...
                'Visualization',struct('NodeCapture',newer,'Frames',{{@mustNotRun}}));
            report=mdemat.application.experiment.scientificReport(result,observation=observation);
            test.verifyEqual(report.AcceptedTime,.012);
            test.verifyEqual(report.DisplayCapture.CapturedFrameCount,1);
            test.verifyEqual(report.DisplayCapture.Records.AcceptedTime,.012);
            test.verifyEqual(report.DisplayCapture.UnreachedTimes,[.015,.03,.04]);
            test.verifyFalse(isfield(report.Runtime.Experiment,'Visualization'));
            observation.Visualization.NodeCapture=@mustNotRun;
            fallback=mdemat.application.experiment.scientificReport(result,observation=observation);
            test.verifyEqual(fallback.DisplayCapture.CapturedFrameCount,2);
        end
        function portableInspectionPreservesTheSameScientificObservation(test)
            result=measuredResult(measuredCapture());
            original=mdemat.application.experiment.scientificReport(result);
            packet=mdemat.application.experiment.portableResult(result);
            restored=mdemat.application.experiment.restorePortableResult(packet);
            imported=mdemat.application.experiment.scientificReport(restored);
            test.verifyEqual(imported.DisplayCapture,original.DisplayCapture);
            test.verifyEqual(imported.AcceptedTime,original.AcceptedTime);
            test.verifyEqual(imported.Accuracy,original.Accuracy);
        end
        function continuousModeDoesNotAddEmptyGuiBookkeepingToTheReport(test)
            capture=measuredCapture();capture.Mode="realtime";
            result=measuredResult(capture);
            observation=struct('Visualization',struct('NodeCapture',capture));
            report=mdemat.application.experiment.scientificReport(result,observation=observation);
            test.verifyFalse(isfield(report,'DisplayCapture'));
            test.verifyFalse(isfield(report.Runtime.Experiment,'Visualization'));
            test.verifyTrue(mdemat.utils.base.isPlainValue(report));
        end
        function oversizedMetadataHasAnExplicitBoundedPreview(test)
            capture=measuredCapture();capture.RequestedTimes=(0:512)/100;
            capture.Records=repmat(capture.Records(1),1,513);capture.CapturedFrameCount=513;
            result=measuredResult(capture);
            report=mdemat.application.experiment.scientificReport(result);
            test.verifyNumElements(report.DisplayCapture.RequestedTimes,512);
            test.verifyNumElements(report.DisplayCapture.Records,512);
            test.verifyEqual(report.DisplayCapture.CapturedFrameCount,513);
            test.verifyTrue(report.DisplayCapture.SummaryTruncated);
            test.verifyTrue(all(ismember(["RequestedTimes","Records"],report.DisplayCapture.TruncatedFields)));
        end
        function anActualHeatRunExportsRequestedAndAcceptedTimeSeparately(test)
            parameters=struct('method',"fdm",'resolution',4,'finalTime',.02,'dt',.01, ...
                'plot',false,'outputDirectory',"");
            owner=mdemat.application.experiment.ExperimentRun( ...
                mdemat.application.experiment.validateRequest("heatExample",parameters));
            test.addTeardown(@()delete(owner));
            result=owner.run(visualizationMode="timeNodes",visualizationTimes=[.005,.015,.03]);
            test.assertEqual(owner.State,"COMPLETED");
            source=owner.FrameCaptureReport;
            report=mdemat.application.experiment.scientificReport(result,observation=owner.ObservationReport);
            test.verifyEqual(report.DisplayCapture.CapturedFrameCount,2);
            test.verifyEqual(report.DisplayCapture.RequestedTimes,[.005,.015,.03]);
            test.verifyEqual([report.DisplayCapture.Records.AcceptedTime],[.01,.02],'AbsTol',2e-15);
            test.verifyEqual(report.DisplayCapture.UnreachedTimes,.03);
            test.verifyEqual(report.DisplayCapture.Records,source.Records);
            test.verifyEqual(result.Solution.Time,.02,'AbsTol',2e-15);
            test.verifyFalse(report.DisplayCapture.AllObservedNodesRetained);
        end
    end
end

function value=measuredCapture()
records(1)=struct('Index',1,'RequestedTimes',[0,.01],'AcceptedTime',.012, ...
    'Pass',1,'ProcessId',7,'Method',"Be",'Bytes',4096);
records(2)=struct('Index',2,'RequestedTimes',.015,'AcceptedTime',.02, ...
    'Pass',1,'ProcessId',7,'Method',"Be",'Bytes',5120);
passes=struct('Pass',1,'ProcessId',7,'Method',"Be",'LastObservedTime',.02, ...
    'CapturedNodeCount',3,'UnreachedTimes',[.03,.04]);
value=struct('Mode',"timeNodes",'RequestedTimes',[0,.01,.015,.03,.04], ...
    'CapturedFrameCount',2,'RetainedBytes',9216,'MaximumBytes',128*1024^2, ...
    'MaximumFrames',512,'RetentionLimitReached',false,'RetentionError',"", ...
    'Records',records,'Passes',passes,'UnreachedTimes',[.03,.04], ...
    'AllObservedNodesRetained',false, ...
    'TimePolicy','First available accepted endpoint at or after each requested time; no interpolation or time-step changes', ...
    'MemoryScope','Cumulative WHOS storage of saved plain packets; not MATLAB process peak memory');
end

function result=measuredResult(capture)
result=mdemat.common.execution.exampleResult("ode","nodes","notApplicable", ...
    solution=struct('U',[2;3],'Time',.02),report=struct('Status',"PARTIAL"), ...
    details=struct('FrameCaptureReport',capture));
end

function mustNotRun()
error('mdemat:test:UnexpectedExecution','A scientific report must never invoke callback data.');
end
