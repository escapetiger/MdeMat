classdef TestPureTimeStageSource < matlab.unittest.TestCase
    % The pure-time source is one mathematical constant per implicit stage.
    % These checks use scalar algebra / the published tableau independently
    % of the integrator's residual closure and linear workspace.
    methods (Test)
        function eulerAndBdfBindSourceOnceWithoutFreezingTheReaction(test)
            sampled = zeros(1, 0);
            initialTime = 2;
            step = .1;
            names = ["be", "bdf2", "bdf3"];
            for name = names
                sampled = zeros(1, 0);
                method = mdemat.common.dae.structured.createIntegrator(name, [2, 3]);
                if name == "bdf3", method.Startup = "legacy"; end
                method.NonlinearTolerance = 1e-13;
                method.setTimeStep(dt=step);
                method.update(1);
                value = method.step(F=@(u)-u.^2, ...
                    S=struct('timeFunction', @source));
                rhs = 1+step*(1+(initialTime+step)^2);
                expected = 2*rhs/(1+sqrt(1+4*step*rhs));
                test.verifyEqual(value, expected, char(name), 'AbsTol', 3e-12);
                test.verifyEqual(sampled, initialTime+step, char(name), 'AbsTol', 2e-15);
                test.verifyLessThan(abs(value+step*value^2-rhs), 3e-12, char(name));
                test.verifyNotEmpty(method.SolveReports, char(name));
                test.verifyEqual(method.Time.Now, initialTime, char(name));
            end
            function value = source(time)
                sampled(end+1) = time;
                value = 1+time^2;
            end
        end

        function augmentedEulerAndBdfKeepCurrentConstraintsAndNonlinearTerm(test)
            sampled = zeros(1, 0);
            names = ["be", "bdf2", "bdf3"];
            for name = names
                sampled = zeros(1, 0);
                method = mdemat.common.dae.structured.createIntegrator(name, .1);
                if name == "bdf3", method.Startup = "legacy"; end
                method.NonlinearTolerance = 1e-13;
                method.setTimeStep(dt=.1);
                method.update([1; 0]);
                value = method.step(M=1, F=@(u)-u(1)^2, P=1, A=0, B=1, ...
                    C=struct('timeFunction', @(t)2*t), ...
                    S=struct('timeFunction', @source));
                rhs = 1+.1*(1+.1^2+2*.1);
                expected = 2*rhs/(1+sqrt(1+.4*rhs));
                test.verifyEqual(value, [expected; .2], char(name), 'AbsTol', 3e-12);
                test.verifyEqual(sampled, .1, char(name), 'AbsTol', 2e-15);
                test.verifyLessThan(abs(value(1)+.1*value(1)^2-rhs), 3e-12, char(name));
            end
            function value = source(time)
                sampled(end+1) = time;
                value = 1+time^2;
            end
        end

        function dirkSamplesEachPhysicalStageTwiceAndMatchesItsTableau(test)
            sampled = zeros(1, 0);
            names = ["imp", "sdirk2", "sdirk3", "sdirk4", "esdirk3"];
            for name = names
                sampled = zeros(1, 0);
                method = mdemat.common.dae.structured.createIntegrator(name, [2, 3]);
                method.NonlinearTolerance = 1e-13;
                method.setTimeStep(dt=.1);
                method.update(1);
                value = method.step(F=@(u)-u, S=struct('timeFunction', @source));
                times = 2+.1*method.c(:);
                stages = (eye(method.NStages)+.1*method.A) \ ...
                    (ones(method.NStages, 1)+.1*method.A*(1+times));
                expected = 1+.1*method.b(:).'*(-stages+1+times);
                test.verifyEqual(value, expected, char(name), 'AbsTol', 3e-12);
                % One residual binding and one final derivative evaluation.
                % The explicit first ESDIRK stage also has two evaluations.
                expectedTimes = repelem(times, 2);
                test.verifyEqual(sampled(:), expectedTimes(:), char(name), 'AbsTol', 3e-15);
                test.verifyEqual(numel(sampled), 2*method.NStages, char(name));
            end
            function value = source(time)
                sampled(end+1) = time;
                value = 1+time;
            end
        end

        function unknownSourceCallbacksStillSeeNewtonCandidates(test)
            candidates = zeros(1, 0);
            method = mdemat.common.dae.structured.BeIntegrator(.1);
            method.NonlinearTolerance = 1e-13;
            method.setTimeStep(dt=.1);
            method.update(1);
            value = method.step(S=@source);
            rhs = 1+.1*.1;
            expected = 2*rhs/(1+sqrt(1+.4*rhs));
            test.verifyEqual(value, expected, 'AbsTol', 3e-12);
            test.verifyLessThan(abs(value+.1*value^2-rhs), 3e-12);
            test.verifyGreaterThan(numel(candidates), 1);
            test.verifyGreaterThan(max(candidates)-min(candidates), .01);
            test.verifyNotEmpty(method.SolveReports);
            function result = source(state, time)
                candidates(end+1) = state;
                result = -state.^2+time;
            end
        end

        function bdf3DefaultStartupAndMultistepSourceHaveSeparateEpochs(test)
            sampled = zeros(1, 0);
            method = mdemat.common.dae.structured.Bdf3Integrator(.3);
            method.NonlinearTolerance = 1e-13;
            starter = mdemat.common.dae.structured.Sdirk3Integrator(.3);
            expected = 1;
            expectedHistory = 1;
            method.update(1);
            for accepted = 1:3
                sampled = zeros(1, 0);
                method.setTimeStep(dt=.1);
                value = method.step(F=@(u)-u, S=struct('timeFunction', @source));
                if accepted <= 2
                    times = (accepted-1)*.1+.1*starter.c(:);
                    stages = (eye(starter.NStages)+.1*starter.A) \ ...
                        (expected*ones(starter.NStages, 1)+.1*starter.A*(1+times));
                    expected = expected+.1*starter.b(:).'*(-stages+1+times);
                    test.verifyEqual(sampled(:), repelem(times, 2), 'AbsTol', 4e-15);
                else
                    % Constant-step BDF3, independently of its coefficient code.
                    expected = ((18*expectedHistory(3)-9*expectedHistory(2) ...
                        +2*expectedHistory(1))/11+.1*6/11*1.3)/(1+.1*6/11);
                    test.verifyEqual(sampled, .3, 'AbsTol', 4e-15);
                end
                test.verifyEqual(value, expected, 'AbsTol', 5e-12);
                expectedHistory(end+1) = expected;
                method.update(value);
                method.advance();
            end
            function result = source(time)
                sampled(end+1) = time;
                result = 1+time;
            end
        end

        function splitFactorsBindAtActualSubflowTargetTimes(test)
            firstTimes = zeros(1, 0);
            secondTimes = zeros(1, 0);
            first = mdemat.common.dae.structured.BeIntegrator(.1);
            second = mdemat.common.dae.structured.BeIntegrator(.1);
            first.NonlinearTolerance = 1e-13;
            second.NonlinearTolerance = 1e-13;
            method = mdemat.common.splitting.StrangIntegrator(factors={first, second});
            method.setTimeStep(dt=.1);
            method.update(1);
            value = method.step(F={@(u)-u.^2, @(u)-u.^2}, ...
                S={struct('timeFunction', @firstSource), ...
                struct('timeFunction', @secondSource)});
            expected = 1;
            for stage = [.05, .05; .1, .1; .05, .1].'
                step = stage(1);
                rhs = expected+step*(1+stage(2));
                expected = 2*rhs/(1+sqrt(1+4*step*rhs));
            end
            test.verifyEqual(value, expected, 'AbsTol', 4e-12);
            test.verifyEqual(firstTimes, [.05, .1], 'AbsTol', 3e-15);
            test.verifyEqual(secondTimes, .1, 'AbsTol', 3e-15);
            test.verifyEqual([method.Time.Now, first.Time.Now, second.Time.Now], [0, 0, 0]);
            function result = firstSource(time)
                firstTimes(end+1) = time;
                result = 1+time;
            end
            function result = secondSource(time)
                secondTimes(end+1) = time;
                result = 1+time;
            end
        end

        function imexRetainsExplicitSourceSamplingWithoutAnImplicitSourceCache(test)
            sampled = zeros(1, 0);
            method = mdemat.common.dae.structured.Ars111Integrator(.1);
            method.NonlinearTolerance = 1e-13;
            method.setTimeStep(dt=.1);
            method.update(1);
            value = method.step(L=@(u)-u.^2, S=struct('timeFunction', @source));
            % ARS111 uses S(t_n) explicitly and L(u_{n+1})u_{n+1} implicitly.
            expected = fzero(@(u)u+.1*u^3-1.2, [0, 2]);
            test.verifyEqual(value, expected, 'AbsTol', 3e-12);
            test.verifyEqual(sampled, [0, .1], 'AbsTol', 3e-15);
            test.verifyLessThan(abs(value+.1*value^3-1.2), 3e-12);
            function result = source(time)
                sampled(end+1) = time;
                result = 2+time;
            end
        end
    end
end
