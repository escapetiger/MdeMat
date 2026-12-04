classdef TestPublicRuntime < matlab.unittest.TestCase
    %TESTPUBLICRUNTIME Optional value reporting preserves public numerical APIs.
    properties (TestParameter)
        evolution = {'advection', 'diffusion'}
        application = {'radiation', 'plasma'}
    end
    methods (Test)
        function linearEventsDescribeOnlyInitializedAndAcceptedValues(test)
            events = {};
            [~, partial] = mdemat.common.dae.structured.integrateLinear([1; 2], ...
                mdemat.common.dae.structured.Bdf2Integrator(0.5), dt=0.1, ...
                linear=diag([-1, -2]), maxSteps=2);
            [~, report, history] = mdemat.common.dae.structured.integrateLinear([1; 2], ...
                mdemat.common.dae.structured.Bdf2Integrator(0.5), dt=0.1, ...
                linear=diag([-1, -2]), checkpoint=partial.Checkpoint, ...
                storeHistory=true, callback=@collect);
            test.verifyEqual(events{1}.phase, 'initialized');
            test.verifyEqual(events{1}.time, partial.FinalTime);
            test.verifyEqual(events{1}.step, 0);
            test.verifyEqual(numel(events), report.Steps+1);
            test.verifyEqual(cellfun(@(event) event.time, events).', history.Time);
            test.verifyEqual(cellfun(@(event) event.step, events), 0:report.Steps);
            test.verifyTrue(all(cellfun(@(event) event.finalTime == 0.5, events)));
            test.verifyTrue(all(cellfun(@(event) strcmp(event.phase, 'accepted'), events(2:end))));

            function collect(event)
                events{end+1} = event;
            end
        end

        function evolutionOptInPreservesAcceptedCoefficientsAndHistory(test, evolution)
            space = TestPublicRuntime.spatial();
            [solver, problem, constructor] = TestPublicRuntime.evolutionCase(evolution);
            % Nested callbacks make the method workspace static. evalc may
            % update these variables only after they have been declared.
            quiet = struct(); quietReport = struct(); quietHistory = struct();
            observed = struct(); report = struct(); history = struct();
            quietText = evalc(['[quiet, quietReport, quietHistory] = solver(problem, space, ' ...
                'constructor(0.03), dt=0.01, storeHistory=true);']);
            test.verifyEmpty(quietText);
            test.verifyFalse(isfield(quietReport, 'Runtime'));
            events = {};
            runtime = struct('Level', 1, 'UpdateInterval', 0, ...
                'MemoryEnabled', false, 'Callback', @collect);
            text = evalc(['[observed, report, history] = solver(problem, space, ' ...
                'constructor(0.03), dt=0.01, storeHistory=true, runtime=runtime);']);
            test.verifySubstring(text, '[run]');
            test.verifyEqual(observed, quiet);
            test.verifyEqual(history, quietHistory);
            test.verifyEqual(report.Time.StepSizes, quietReport.Time.StepSizes);
            test.verifyEqual(report.Time.Checkpoint, quietReport.Time.Checkpoint);
            test.verifyEqual(report.Runtime.AcceptedStep, report.Time.Steps);
            test.verifyEqual(report.Runtime.Status, 'COMPLETED');
            test.verifyTrue(report.Runtime.CompletedHorizon);
            test.verifyEqual(report.Runtime.Progress, 1, AbsTol=eps);
            test.verifySubstring(report.Runtime.Scope, 'spatial assembly is timed separately');
            test.verifyEqual(events{1}.Time, 0);
            test.verifyEqual(events{end}.Time, observed.Time);
            test.verifyEqual(events{end}.Status, 'COMPLETED');

            function collect(event)
                events{end+1} = event;
            end
        end

        function boundedEvolutionAndResumeUseTheirActualSegmentOrigin(test)
            space = TestPublicRuntime.spatial();
            [solver, problem, constructor] = TestPublicRuntime.evolutionCase('advection');
            runtime = struct('MemoryEnabled', false, 'UpdateInterval', 0);
            [~, partial] = solver(problem, space, constructor(0.05), ...
                dt=0.01, maxSteps=2, runtime=runtime);
            test.verifyFalse(partial.Time.Completed);
            test.verifyFalse(partial.Runtime.CompletedHorizon);
            test.verifyEqual(partial.Runtime.Status, 'PARTIAL');
            test.verifyEqual(partial.Runtime.Progress, 0.4, AbsTol=2*eps);
            events = {};
            runtime.Callback = @collect;
            [resumed, report] = solver(problem, space, constructor(0.05), dt=0.01, ...
                checkpoint=partial.Time.Checkpoint, runtime=runtime);
            whole = solver(problem, space, constructor(0.05), dt=0.01);
            test.verifyEqual(resumed, whole);
            test.verifyEqual(events{1}.InitialTime, partial.Time.FinalTime);
            test.verifyEqual(events{1}.Time, partial.Time.FinalTime);
            test.verifyEqual(events{1}.Progress, 0);
            test.verifyEqual(report.Runtime.AcceptedStep, report.Time.Steps);
            test.verifyEqual(report.Runtime.InitialTime, partial.Time.FinalTime);
            test.verifyEqual(report.Runtime.Status, 'COMPLETED');

            function collect(event)
                events{end+1} = event;
            end
        end

        function staticSolveReportsStagesWithoutInventingTimeProgress(test)
            space = TestPublicRuntime.spatial();
            problem = mdemat.application.elliptic.poissonProblem(2, ...
                boundaryType="dirichlet", boundaryValue=@(x) zeros(1, size(x, 2)));
            quiet = struct(); quietReport = struct();
            quietText = evalc(['[quiet, quietReport] = ' ...
                'mdemat.application.elliptic.solvePoisson(problem, space);']);
            test.verifyEmpty(quietText);
            test.verifyFalse(isfield(quietReport, 'Runtime'));
            events = {};
            runtime = struct('MemoryEnabled', false, 'Callback', @collect);
            [observed, report] = mdemat.application.elliptic.solvePoisson( ...
                problem, space, runtime=runtime);
            test.verifyEqual(observed, quiet);
            test.verifyEqual(report.RelativeResidual, quietReport.RelativeResidual);
            test.verifyEmpty(report.Runtime.Time);
            test.verifyTrue(isnan(report.Runtime.Progress));
            test.verifyTrue(isnan(report.Runtime.EstimatedRemainingSeconds));
            test.verifyEqual(events{1}.Phase, 'Initialization');
            test.verifyEqual(events{2}.Phase, 'Integration');
            test.verifyEqual(events{end}.Status, 'COMPLETED');
            test.verifyGreaterThanOrEqual(report.Runtime.StageSeconds.Initialization, 0);
            test.verifyGreaterThanOrEqual(report.Runtime.StageSeconds.Integration, 0);

            function collect(event)
                events{end+1} = event;
            end
        end

        function applicationSolvesForwardRuntimeWithoutCreatingObservers(test, application)
            [solver, problem] = TestPublicRuntime.applicationCase(application);
            quiet = struct(); quietScheme = [];
            quietText = evalc('[quiet, quietScheme] = solver(problem);');
            test.verifyEmpty(quietText);
            test.verifyFalse(isfield(quiet.execution, 'runtime'));
            events = {};
            runtime = struct('MemoryEnabled', false, 'Callback', @collect, 'UpdateInterval', 0);
            [observed, scheme] = solver(problem, runtime=runtime);
            test.verifyEqual(observed.state.Dofs, quiet.state.Dofs);
            test.verifyEqual(observed.times, quiet.times);
            test.verifyEqual(observed.diagnostics, quiet.diagnostics);
            test.verifyEqual(observed.execution.runtime.AcceptedStep, observed.execution.steps);
            test.verifyEqual(events{end}.Status, 'COMPLETED');
            test.verifyEmpty(quietScheme.Observers.timer);
            test.verifyEmpty(scheme.Observers.timer);
            test.verifyEmpty(scheme.Observers.visualizer);

            function collect(event)
                events{end+1} = event;
            end
        end

        function repeatedApplicationComputeBindsItsActualInitializedOrigin(test, application)
            [solver, problem] = TestPublicRuntime.applicationCase(application);
            [firstQuiet, quietScheme] = solver(problem);
            [firstObserved, observedScheme] = solver(problem);
            test.verifyEqual(quietScheme.TDisc.Time.Now, problem.finalTime);
            test.verifyEqual(observedScheme.TDisc.Time.Now, problem.finalTime);
            quiet = struct(); observed = struct();
            quietText = evalc(['quiet = mdemat.custom.execution.compute(' ...
                'quietScheme, firstQuiet.state);']);
            events = {};
            runtime = struct('MemoryEnabled', false, 'Callback', @collect, 'UpdateInterval', 0);
            observedText = evalc(['observed = mdemat.custom.execution.compute(' ...
                'observedScheme, firstObserved.state, runtime=runtime);']);
            test.verifyEmpty(quietText);
            test.verifyEmpty(observedText);
            test.verifyEqual(observed.state.Dofs, quiet.state.Dofs);
            test.verifyEqual(observed.diagnostics, quiet.diagnostics);
            test.verifyEqual(observed.times, quiet.times);
            test.verifyEqual(observed.times(1), 0);
            test.verifyEqual(observed.execution.steps, 2);
            report = observed.execution.runtime;
            test.verifyEqual(report.InitialTime, 0);
            test.verifyEqual(report.FinalTime, problem.finalTime);
            test.verifyEqual(report.Time, problem.finalTime);
            test.verifyEqual(report.AcceptedStep, observed.execution.steps);
            test.verifyEqual(report.Progress, 1);
            test.verifyEqual(report.Status, 'COMPLETED');
            test.verifyEqual(events{end}.AcceptedStep, 2);
            test.verifyEqual(events{end}.InitialTime, 0);
            test.verifyEqual(events{end}.Time, problem.finalTime);

            function collect(event)
                events{end+1} = event;
            end
        end
    end
    methods (Static, Access = private)
        function space = spatial()
            mesh = mdemat.data.mesh.Grid.uniform([0, 1], 4);
            element = mdemat.common.fem.orthotopeExpansion(1, 2, representation="nodal");
            space = mdemat.common.fem.Space(mesh, element);
        end

        function [solver, problem, constructor] = evolutionCase(family)
            initial = @(x) 1+0.1*sin(2*pi*x(1, :));
            if strcmp(family, 'advection')
                solver = @mdemat.application.hyperbolic.solveAdvection;
                problem = mdemat.application.hyperbolic.advectionProblem(1, initial);
                constructor = @mdemat.common.dae.structured.Exrk4Integrator;
            else
                solver = @mdemat.application.parabolic.solveDiffusion;
                problem = mdemat.application.parabolic.diffusionProblem(0.1, initial);
                constructor = @mdemat.common.dae.structured.Sdirk2Integrator;
            end
        end

        function [solver, problem] = applicationCase(family)
            space = TestPublicRuntime.spatial();
            if strcmp(family, 'radiation')
                velocity = mdemat.custom.kinetic.WeightedSumSpace( ...
                     ...
                    mdemat.common.spm.angularSpace(1, 1, reduction='topology'), ...
                     ...
                    mdemat.custom.kinetic.angularSamples(1, 2, reduction='topology'));
                problem = mdemat.application.radiation.problem(space, velocity, 1, 0.002, 0.001);
                solver = @mdemat.application.radiation.solve;
            else
                velocity =  ...
                    mdemat.common.spm.hermiteSpace(1, 3, temperature=1);
                initial = @(x, count) [ones(1, size(x, 2)); zeros(count-1, size(x, 2))];
                problem = mdemat.application.plasma.problem(space, velocity, initial, ...
                    0.002, 0.001, config=struct('vBBox', [-3, 3]));
                solver = @mdemat.application.plasma.solve;
            end
        end
    end
end
