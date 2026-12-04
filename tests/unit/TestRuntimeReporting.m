classdef TestRuntimeReporting < matlab.unittest.TestCase
    % Observation reports must preserve accepted numerical state and identity.
    methods (TestClassSetup)
        function addControlledScheme(test)
            folder = fileparts(mfilename('fullpath'));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(folder, 'fixtures', 'runtime')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(folder, 'persistence')));
        end
    end
    methods (Test)
        function segmentProgressEtaAndExclusivePhasesAreDeterministic(test)
            clock = fakeClock();
            collector = collectValues();
            settings = runtimeSettings(); settings.Callback = collector.add;
            tracker = mdemat.custom.execution.runtimeReport(settings, ...
                initialTime=4, finalTime=6, clock=clock.now);
            tracker.phase('Initialization', true);
            clock.advance(2);
            tracker.phase('Integration');
            clock.advance(3);
            tracker.accepted(1, 5);
            report = tracker.snapshot();
            test.verifyEqual(report.Progress, 0.5);
            test.verifyEqual(report.EstimatedRemainingSeconds, 3);
            test.verifyEqual(report.ElapsedSeconds, 5);
            clock.advance(3);
            tracker.accepted(2, 6);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Progress, 1);
            test.verifyEqual(report.EstimatedRemainingSeconds, 0);
            test.verifyEqual(report.StageSeconds.Initialization, 2);
            test.verifyEqual(report.StageSeconds.Integration, 6);
            test.verifyEqual(sum(structfun(@double, report.StageSeconds)), report.ElapsedSeconds);
            frozen = tracker.snapshot(); clock.advance(10);
            test.verifyEqual(tracker.snapshot(), frozen);
            values = collector.read();
            test.verifyEqual(values{end}.Status, 'COMPLETED');
            test.verifyEqual(values{end}.AcceptedStep, 2);
        end

        function throttlingKeepsAcceptedBookkeepingAndForcesFailureNotification(test)
            clock = fakeClock(); collector = collectValues();
            settings = runtimeSettings();
            settings.Callback = collector.add; settings.UpdateInterval = 10;
            tracker = mdemat.custom.execution.runtimeReport(settings, ...
                initialTime=0, finalTime=1, clock=clock.now);
            tracker.phase('Initialization', true);
            clock.advance(0.1); tracker.accepted(1, 0.1);
            clock.advance(0.1); tracker.accepted(2, 0.2);
            test.verifyEqual(numel(collector.read()), 1);
            report = tracker.snapshot();
            test.verifyEqual(report.AcceptedStep, 2);
            test.verifyEqual(report.Time, 0.2);
            report = tracker.finish('FAILED', 'fixture:Failure', 'Stopped at the last accepted state.');
            test.verifyEqual(report.Status, 'FAILED');
            test.verifyEqual(report.Progress, 0.2);
            test.verifyEqual(report.ErrorIdentifier, 'fixture:Failure');
            values = collector.read();
            test.verifyEqual(numel(values), 2);
            test.verifyEqual(values{end}.Status, 'FAILED');
            test.verifyEqual(values{end}.AcceptedStep, 2);
        end

        function memorySamplingHasItsOwnCadenceAndDoesNotClaimPeak(test)
            clock = fakeClock(); sampler = memorySamples([100, 200, 150, 125]);
            collector = collectValues(); settings = runtimeSettings();
            settings.Callback = collector.add; settings.UpdateInterval = 10;
            settings.MemoryEnabled = true; settings.MemoryInterval = 1;
            tracker = mdemat.custom.execution.runtimeReport(settings, ...
                initialTime=0, finalTime=1, clock=clock.now, memorySampler=sampler.sample);
            tracker.phase('Initialization', true);
            clock.advance(1); tracker.accepted(1, 0.25);
            clock.advance(1); tracker.accepted(2, 0.5);
            test.verifyEqual(sampler.count(), 3);
            test.verifyEqual(numel(collector.read()), 1);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Memory.StartBytes, 100);
            test.verifyEqual(report.Memory.EndBytes, 125);
            test.verifyEqual(report.Memory.SampledMaxBytes, 200);
            test.verifyEqual(report.Memory.SampleCount, 4);
            test.verifyFalse(report.Memory.PeakMeasured);
            test.verifySubstring(report.Memory.Scope, 'not actual peak');
        end

        function observerWorkIsCountedOnceOutsideNumericalPhases(test)
            clock = fakeClock(); settings = runtimeSettings();
            settings.UpdateInterval = 0;
            settings.Callback = @(value) clock.advance(0.25);
            tracker = mdemat.custom.execution.runtimeReport(settings, ...
                initialTime=0, finalTime=1, clock=clock.now);
            tracker.phase('Initialization', true);
            clock.advance(1); tracker.phase('Integration');
            clock.advance(2); tracker.accepted(1, 1);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.StageSeconds.Initialization, 1);
            test.verifyEqual(report.StageSeconds.Integration, 2);
            test.verifyEqual(report.StageSeconds.Reporting, 0.75);
            test.verifyEqual(report.ElapsedSeconds, 3.75);
            test.verifyEqual(sum(structfun(@double, report.StageSeconds)), 3.75);
        end

        function unavailableAndFailingMemoryRetainReasonWithoutStoppingTheRun(test)
            settings = runtimeSettings(); settings.MemoryEnabled = true;
            sampler = @() struct('Available', false, 'Bytes', NaN, 'Reason', 'Unsupported platform.');
            tracker = mdemat.custom.execution.runtimeReport(settings, memorySampler=sampler);
            tracker.phase('Initialization', true);
            report = tracker.finish('COMPLETED');
            test.verifyFalse(report.Memory.Available);
            test.verifyTrue(isnan(report.Memory.SampledMaxBytes));
            test.verifyEqual(report.Memory.SampleCount, 0);
            test.verifySubstring(report.Memory.Reason, 'Unsupported platform');
            tracker = mdemat.custom.execution.runtimeReport(settings, memorySampler=@failSampler);
            tracker.phase('Initialization', true);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyFalse(report.Memory.Available);
            test.verifySubstring(report.Memory.Reason, 'Deliberate sample failure');
            malformed = @() struct('Available', [true, false], 'Bytes', 1, 'Reason', '');
            tracker = mdemat.custom.execution.runtimeReport(settings, memorySampler=malformed);
            tracker.phase('Initialization', true);
            report = tracker.finish('COMPLETED');
            test.verifyFalse(report.Memory.Available);
            test.verifyClass(report.Memory.Available, 'logical');
        end

        function callbackAndClosedStreamFailuresAreIsolated(test)
            settings = runtimeSettings(); settings.UpdateInterval = 0;
            settings.Callback = @failObserver;
            tracker = mdemat.custom.execution.runtimeReport(settings);
            tracker.phase('Initialization', true);
            tracker.accepted(1, 1);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.ObserverStatus, 'FAILED');
            test.verifyNumElements(report.ObservationErrors, 1);
            test.verifyEqual(report.ObservationErrors.Identifier, 'fixture:Observer');
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(temporary.Folder, 'closed.log');
            fid = fopen(file, 'w'); test.assertGreaterThan(fid, 2); fclose(fid);
            settings.Callback = []; settings.Level = 1; settings.File = fid;
            tracker = mdemat.custom.execution.runtimeReport(settings);
            tracker.phase('Initialization', true);
            tracker.accepted(1, 1);
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.ObserverStatus, 'FAILED');
            test.verifyNumElements(report.ObservationErrors, 1);
        end

        function formatterUsesOnlyValidatedScalarSnapshots(test)
            settings = mdemat.utils.analyze.progressSettings();
            test.verifyEqual(settings.Level, 0);
            test.verifyEqual(settings.UpdateInterval, 0.5);
            test.verifyTrue(settings.MemoryEnabled);
            test.verifyEqual(settings, mdemat.utils.analyze.progressSettings(struct()));
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            fid = fopen(fullfile(temporary.Folder, 'progress.log'), 'w');
            test.assertGreaterThan(fid, 2);
            guard = onCleanup(@() fclose(fid));
            value = progressSnapshot();
            line = mdemat.utils.analyze.reportProgress(value, file=fid);
            test.verifySubstring(line, '25.0%');
            test.verifySubstring(line, 'MATLAB=n/a');
            test.verifySubstring(line, 'ETA~=3 s');
            bad = value; bad.Phase = struct('Unexpected', 1);
            test.verifyError(@() mdemat.utils.analyze.reportProgress(bad, file=fid), ...
                'mdemat:analyze:ProgressSnapshot');
            bad = value; bad.Status = 'UNKNOWN_STATUS';
            test.verifyError(@() mdemat.utils.analyze.reportProgress(bad, file=fid), ...
                'mdemat:analyze:ProgressSnapshot');
            bad = value; bad.Memory.Available = 1;
            test.verifyError(@() mdemat.utils.analyze.reportProgress(bad, file=fid), ...
                'mdemat:analyze:ProgressSnapshot');
            bad = value; bad.FinalTime = struct('Unexpected', 1);
            test.verifyError(@() mdemat.utils.analyze.reportProgress(bad, file=fid), ...
                'mdemat:analyze:ProgressSnapshot');
            bad = value; bad.FinalTime = [1, 2];
            test.verifyError(@() mdemat.utils.analyze.reportProgress(bad, file=fid), ...
                'mdemat:analyze:ProgressSnapshot');
            clear guard
        end

        function zeroDurationHasExplicitTerminalProgress(test)
            settings = runtimeSettings();
            tracker = mdemat.custom.execution.runtimeReport(settings, initialTime=2, finalTime=2);
            before = tracker.snapshot();
            test.verifyTrue(isnan(before.Progress));
            report = tracker.finish('COMPLETED');
            test.verifyEqual(report.Progress, 1);
            test.verifyEqual(report.EstimatedRemainingSeconds, 0);
            test.verifyEqual(report.AcceptedStep, 0);
        end

        function actualQuietAndObservedRunsHaveIdenticalAcceptedValues(test)
            [quiet, state] = controlledRun(0.3, 0.1);
            output = evalc('[state, quietReport] = quiet.run(state);');
            test.verifyEmpty(output);
            collector = collectValues();
            [observed, other] = controlledRun(0.3, 0.1);
            observed.setObservation('runtime', struct('Level', 0, 'UpdateInterval', 0, ...
                'MemoryEnabled', false, 'Callback', collector.add));
            output = evalc('[other, report] = observed.run(other);');
            test.verifyEmpty(output);
            test.verifyEqual(other.Dofs, state.Dofs);
            test.verifyEqual(report.AcceptedStep, quietReport.AcceptedStep);
            test.verifyEqual(report.AcceptedStep, 3);
            test.verifyEqual(report.Time, 0.3);
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report, observed.LastRunReport);
            test.verifyEqual(sum(structfun(@double, report.StageSeconds)), ...
                report.ElapsedSeconds, AbsTol=1e-9);
            values = collector.read();
            updates = values(cellfun(@(item) strcmp(item.Status, 'RUNNING') && ...
                strcmp(item.Phase, 'Integration'), values));
            test.verifyEqual(cellfun(@(item) item.AcceptedStep, updates), 1:3);
            test.verifyEqual(values{end}.Status, 'COMPLETED');
            test.verifyFalse(report.Memory.PeakMeasured);
        end

        function steadyRunUsesStagesWithoutInventingATimeFraction(test)
            config = struct('nDims', 1, 'xBBox', [0, 1], ...
                'force', @(x) zeros(1, size(x, 2)), 'verbose', 0);
            scheme = mdemat.application.elliptic.LdgScheme(config=config);
            scheme.setObservation('runtime', struct('MemoryEnabled', false));
            state = smallState();
            output = evalc('[state, report] = scheme.run(state);');
            test.verifyEmpty(output);
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.AcceptedStep, 1);
            test.verifyEmpty(report.Time);
            test.verifyTrue(isnan(report.Progress));
            test.verifyTrue(isnan(report.EstimatedRemainingSeconds));
            test.verifyLessThan(norm(state.Dofs.U, Inf), 1e-13);
            test.verifyGreaterThanOrEqual(report.StageSeconds.Initialization, 0);
        end

        function resumedRunReportsOnlyTheNewAcceptedSegment(test)
            config = struct('tFinal', 0.3, 'dt', 0.1, 'cfl', [], 'tOdeIntName', 'be');
            scheme = ResumeSchemeProbe(config);
            state = smallState();
            initial = (1:state.XDisc.NGlobalDofs).';
            scheme.TDisc.setTimeStep(dt=0.1);
            scheme.TDisc.update(initial);
            state.setDof('U', scheme.TDisc.step(L=-speye(numel(initial))));
            scheme.TDisc.advance();
            [state, report] = scheme.run(state, resume=true);
            test.verifyEqual(report.InitialTime, 0.1);
            test.verifyEqual(report.FinalTime, 0.3);
            test.verifyEqual(report.AcceptedStep, 2);
            test.verifyEqual(report.Time, 0.3);
            test.verifyEqual(report.Progress, 1);
            test.verifyEqual(state.Dofs.U, initial/1.1^3, AbsTol=2e-13);
        end

        function numericalComputeIsSilentUnlessRuntimeIsExplicitlyRequested(test)
            config = struct('tFinal', 0.2, 'dt', 0.1, 'cfl', [], ...
                'tOdeIntName', 'be', 'verbose', 1);
            scheme = RuntimeSchemeProbe(config);
            state = smallState();
            legacy = collectValues();
            output = evalc(['result = mdemat.custom.execution.compute(scheme, state, ', ...
                'callback=@(event, value) legacy.add(event));']);
            test.verifyEmpty(output);
            test.verifyFalse(isfield(result.execution, 'runtime'));
            test.verifyEmpty(scheme.getObserver('timer'));
            test.verifyEmpty(scheme.getObserver('visualizer'));
            events = legacy.read();
            test.verifyNumElements(events, 3);
            test.verifyEqual(events{1}, struct('phase', 'initialized', 'time', 0, 'step', 0));
            test.verifyEqual(events{end}, struct('phase', 'accepted', 'time', 0.2, 'step', 2));
            tracked = RuntimeSchemeProbe(config);
            other = smallState();
            snapshots = collectValues();
            output = evalc(['observed = mdemat.custom.execution.compute(tracked, other, ', ...
                'runtime=struct(''Level'',0,''MemoryEnabled'',false,''UpdateInterval'',0,', ...
                '''Callback'',snapshots.add));']);
            test.verifyEmpty(output);
            test.verifyEqual(observed.state.Dofs, result.state.Dofs);
            test.verifyEqual(observed.execution.runtime.AcceptedStep, 2);
            test.verifyEqual(observed.execution.runtime.Status, 'COMPLETED');
            values = snapshots.read();
            test.verifyEqual(values{end}.Status, 'COMPLETED');
        end

        function stepFailureAndReentrantObserverKeepTheLastAcceptedState(test)
            [scheme, state] = controlledRun(0.3, 0.1);
            scheme.FailAtStep = 1;
            test.verifyError(@() scheme.run(state), 'mdemat:test:InjectedStepFailure');
            report = scheme.LastRunReport;
            test.verifyEqual(report.Status, 'FAILED');
            test.verifyEqual(report.AcceptedStep, 1);
            test.verifyEqual(report.Time, 0.1);
            test.verifyEqual(report.ErrorIdentifier, 'mdemat:test:InjectedStepFailure');
            test.verifyEqual(state.Dofs.U, ones(size(state.Dofs.U))/1.1, AbsTol=2e-14);
            scheme.FailAtStep = Inf;
            scheme.setObservation('runtime', struct('Callback', @(value) scheme.run(state), ...
                'UpdateInterval', 0, 'MemoryEnabled', false));
            [state, report] = scheme.run(state);
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.AcceptedStep, 3);
            test.verifyEqual(report.ObserverStatus, 'FAILED');
            test.verifyTrue(any(strcmp({report.ObservationErrors.Identifier}, ...
                'mdemat:execution:ReentrantRun')));
            test.verifyEqual(state.Dofs.U, ones(size(state.Dofs.U))/1.1^3, AbsTol=2e-13);
        end

        function convergenceThirdOutputIncludesEveryActualSolveAndRateFlags(test)
            [scheme, state] = diffusionStudy(false);
            output = evalc('[state, tables, report] = scheme.converge(state);');
            test.verifyEmpty(output);
            test.verifyEqual(report.Schema, 'MdeMat.convergenceReport');
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.ActualSolves, 3);
            test.verifyNumElements(report.Levels, 3);
            test.verifyEqual(report.RequestedLevels, 2);
            test.verifyTrue(all(cellfun(@(x) strcmp(x.Run.Status, 'COMPLETED'), report.Levels)));
            test.verifyGreaterThanOrEqual(report.ElapsedSeconds, ...
                sum(cellfun(@(x) x.Run.ElapsedSeconds, report.Levels)));
            test.verifyFalse(any([report.Assessments.Defined]));
            test.verifyFalse(any([report.Assessments.Finite]));
            test.verifyEqual(tables.U1.L2_Error, zeros(2, 1));
            test.verifyTrue(all(isnan(tables.U1.L2_Order)));
            test.verifyEqual(tables.U1.Properties.UserData.Identity.Comparison, 'interlevel');
            test.verifyEqual(tables.U1.Properties.UserData.RateStatus.L2.Defined, false(2, 1));
            test.verifyEqual(tables.U1.Properties.UserData.RateStatus.L2.Finite, false(2, 1));
            [scheme, state] = diffusionStudy(true);
            [~, tables, report] = scheme.converge(state);
            test.verifyEqual(report.ActualSolves, 2);
            test.verifyEqual(tables.U1.Properties.UserData.Identity.Comparison, 'exact');
            test.verifyEqual(height(tables.U1), 2);
        end

        function studyOutputUsesTheBorrowedStreamAndIsolatesItsFailure(test)
            temporary = test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            file = fullfile(temporary.Folder, 'study.log');
            fid = fopen(file, 'w'); test.assertGreaterThan(fid, 2);
            guard = onCleanup(@() fclose(fid));
            [scheme, state] = diffusionStudy(true);
            scheme.setObservation('runtime', struct('Level', 2, 'File', fid));
            console = evalc('[state, tables, report] = scheme.converge(state);');
            test.verifyEmpty(console);
            clear guard
            text = fileread(file);
            test.verifySubstring(text, '[study]');
            test.verifySubstring(text, 'L2_Error');
            test.verifyEqual(report.Status, 'COMPLETED');
            [scheme, state] = diffusionStudy(true);
            scheme.setObservation('runtime', struct('Level', 2, 'File', fid));
            [~, tables, report] = scheme.converge(state);
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(report.ActualSolves, 2);
            test.verifyNotEmpty(tables.U1);
            test.verifyNotEmpty(report.ObservationErrors);
        end
    end
end

function settings = runtimeSettings()
settings = struct('Level', 0, 'UpdateInterval', 1, 'MemoryInterval', 2, ...
    'MemoryEnabled', false, 'Callback', [], 'File', 1, 'Style', 'lines');
end

function value = progressSnapshot()
value = struct('Phase', 'Integration', 'Status', 'RUNNING', 'AcceptedStep', 2, ...
    'Time', 0.25, 'InitialTime', 0, 'FinalTime', 1, 'Progress', 0.25, ...
    'ElapsedSeconds', 1, 'EstimatedRemainingSeconds', 3, ...
    'Memory', struct('Available', false, 'Bytes', NaN, 'Reason', 'Not sampled.'));
end

function fixture = fakeClock()
time = 0;
fixture = struct('now', @now, 'advance', @advance);
    function stamp = now(), stamp = time; end
    function advance(seconds), time = time+seconds; end
end

function fixture = collectValues()
values = {};
fixture = struct('add', @add, 'read', @read);
    function add(value), values{end+1} = value; end
    function result = read(), result = values; end
end

function fixture = memorySamples(bytes)
count = 0;
fixture = struct('sample', @sample, 'count', @number);
    function value = sample()
        count = count+1;
        value = struct('Available', true, 'Bytes', bytes(min(count, numel(bytes))), 'Reason', '');
    end
    function value = number(), value = count; end
end

function value = failSampler() %#ok<STOUT>
error('fixture:Memory', 'Deliberate sample failure.');
end

function failObserver(~)
error('fixture:Observer', 'Deliberate display callback failure.');
end

function state = smallState()
space = mdemat.common.fem.Space( ...
    mdemat.data.mesh.Grid.uniform([0, 1], 2), ...
    mdemat.common.fem.orthotopeExpansion(1, 1));
state = mdemat.custom.execution.SpatialState(space);
end

function [scheme, state] = controlledRun(finalTime, dt)
scheme = RuntimeSchemeProbe(struct('tFinal', finalTime, 'dt', dt, 'cfl', [], ...
    'tOdeIntName', 'be', 'verbose', 0));
scheme.setObservation('runtime', struct('MemoryEnabled', false));
state = smallState();
end

function [scheme, state] = diffusionStudy(hasExact)
config = struct('nDims', 1, 'xBBox', [0, 1], 'diffusion', 0.1, ...
    'dt', 0.001, 'cfl', [], 'tFinal', 0.002, 'ic', @(x) zeros(1, size(x, 2)), ...
    'bc', [], 'verbose', 0);
if hasExact, config.exact = @zeroReference; end
scheme = mdemat.application.parabolic.LdgScheme(config=config);
scheme.setObservation('runtime', struct('MemoryEnabled', false));
scheme.setObservation('analysis', struct('NLevels', 2, 'PointsPerDimension', 3));
state = smallState();
end

function values = zeroReference(points, varargin)
values = zeros(1, size(points, 2));
end
