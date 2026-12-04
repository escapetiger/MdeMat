classdef TestOdeTime < matlab.unittest.TestCase
    % Independent time-value, accepted-history and numerical-cache contracts.
    methods (Test)
        function preparationAndCommitHaveValueSemantics(test)
            initial = mdemat.common.execution.timeData(1);
            prepared = mdemat.common.execution.prepareTime(initial, 0.3);
            test.verifyEqual(initial.Now, 0);
            test.verifyEqual(initial.Next, 0);
            test.verifyEqual(prepared.Next, 0.3);
            test.verifyEqual(prepared.Count, 1);
            accepted = mdemat.common.execution.commitTime(prepared);
            test.verifyEqual(accepted.Now, 0.3);
            test.verifyEqual(accepted.Next, accepted.Now);
            test.verifyEqual(accepted.Count, 2);
            test.verifyEqual(prepared.Now, 0);
        end

        function unpreparedAndTerminalValuesCannotAdvance(test)
            time = mdemat.common.execution.timeData(0.5);
            test.verifyError(@() mdemat.common.execution.commitTime(time), ...
                'mdemat:ode:UnpreparedTimeStep');
            time = mdemat.common.execution.commitTime(mdemat.common.execution.prepareTime(time, 1));
            test.verifyEqual(time.Now, 0.5);
            test.verifyEqual(time.Count, 2);
            test.verifyError(@() mdemat.common.execution.commitTime(time), 'mdemat:ode:TimeExhausted');
            test.verifyError(@() mdemat.common.execution.prepareTime(time, 1), 'mdemat:ode:TimeExhausted');
            singleton = mdemat.common.execution.timeData(0);
            test.verifyEqual(singleton.Count, 1);
            test.verifyEqual(singleton.Now, singleton.Final);
        end

        function positiveButUnrepresentableIncrementIsRejected(test)
            time = mdemat.common.execution.timeData(1e16+4, initial=1e16);
            test.verifyError(@() mdemat.common.execution.prepareTime(time, 1), 'mdemat:ode:NoTimeProgress');
            bad = time; bad.Next = time.Final+4;
            test.verifyError(@() mdemat.common.execution.commitTime(bad), 'mdemat:ode:InvalidTime');
        end

        function ownerPreservesCflStartupAndAcceptedHistory(test)
            method = mdemat.common.dae.structured.Bdf2Integrator(1);
            test.verifyEqual(method.Time, mdemat.common.execution.timeData(1));
            test.verifyEqual(method.AcceptedStepSizes, [0, 0]);
            method.setTimeStep(h=0.4, C=1, p=1);
            test.verifyEqual(method.StepSize, 0.16, 'AbsTol', 1e-15);
            method.advance();
            method.setTimeStep(h=0.3, C=1, p=1);
            test.verifyEqual(method.StepSize, 0.3, 'AbsTol', 1e-15);
            method.advance();
            test.verifyEqual(method.Time.Now, 0.46, 'AbsTol', 1e-15);
            test.verifyEqual(method.AcceptedStepSizes, [0.3, 0.16], 'AbsTol', 1e-15);
            test.verifyEqual(method.StepSize, 0);
            method.setTimeStep(dt=1);
            method.advance();
            test.verifyTrue(method.IsFinished);
            test.verifyEqual(method.Time.Count, 4);
            method.reset();
            test.verifyEqual(method.Time, mdemat.common.execution.timeData(1));
            test.verifyEqual(method.AcceptedStepSizes, [0, 0]);
        end

        function stepInputConflictsAndFailuresDoNotCommit(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            test.verifyError(@() method.setTimeStep(dt=0.1, h=0.2), ...
                'mdemat:common:ode:OdeIntegrator:InvalidInput');
            method.update(1);
            test.verifyError(@() method.step(L=-1), 'mdemat:ode:InvalidStepSize');
            method.setTimeStep(dt=0.1);
            before = method.Time;
            test.verifyError(@() method.step(F=@(~) injectedFailure()), 'mdemat:test:InjectedOdeFailure');
            test.verifyEqual(method.Time, before);
            test.verifyEqual(method.AcceptedStepSizes, 0);
            test.verifyError(@() mdemat.common.dae.structured.snapshotIntegrator(method), ...
                'mdemat:ode:InvalidCheckpoint');
        end

        function bdf3VariableStepsDifferentiateCubicPolynomials(test)
            method = mdemat.common.dae.structured.Bdf3Integrator(2);
            for h = [0.07, 0.11]
                method.setTimeStep(dt=h);
                method.advance();
            end
            method.setTimeStep(dt=0.13);
            nodes = [0, -cumsum([method.StepSize, method.AcceptedStepSizes(1:2)])];
            weights = [1, method.alpha]/(method.StepSize*method.beta);
            for degree = 0:3
                test.verifyEqual(sum(weights.*nodes.^degree), double(degree == 1), ...
                    'AbsTol', 2e-13);
            end
        end

        function changingNumericOperatorAtFixedStepRebuildsActualSystem(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            value = 1;
            for rate = [1, 2]
                method.setTimeStep(dt=0.1);
                method.update(value);
                value = method.step(L=-rate);
                method.advance();
            end
            test.verifyEqual(value, 1/(1.1*1.2), 'AbsTol', 1e-14);
        end

        function zeroAndSingleFactorSplitsHaveExplicitSemantics(test)
            test.verifyError(@() mdemat.common.splitting.StrangIntegrator(), 'mdemat:ode:InvalidFactors');
            factor = mdemat.common.dae.structured.BeIntegrator(1);
            test.verifyError(@() mdemat.common.splitting.LieTrotterIntegrator(factors={factor, factor}), ...
                'mdemat:ode:AliasedFactors');
            method = mdemat.common.splitting.StrangIntegrator(factors={factor});
            method.setTimeStep(dt=0.2);
            method.update(1);
            value = method.step(L={-1});
            test.verifyEqual(value, 1/1.2, 'AbsTol', 1e-14);
            test.verifyEqual(method.Time.Now, 0);
            test.verifyEqual(factor.Time.Now, 0);
            method.advance();
            test.verifyEqual(method.Time.Now, 0.2);
            test.verifyEqual(factor.Time, method.Time);
        end

        function strangUsesBothPhysicalHalfIntervalsWithoutCommittingThem(test)
            factors = {mdemat.common.dae.structured.Exrk4Integrator(1), mdemat.common.dae.structured.Exrk4Integrator(1)};
            method = mdemat.common.splitting.StrangIntegrator(factors=factors);
            value = 0;
            for step = 1:2
                method.setTimeStep(dt=0.2);
                method.update(value);
                accepted = method.Time.Now;
                value = method.step(S={@(~, t) t, @(~, t) 2*t});
                test.verifyEqual(value, 1.5*(0.2*step)^2, 'AbsTol', 2e-14);
                test.verifyEqual(method.Time.Now, accepted);
                for index = 1:2, test.verifyEqual(factors{index}.Time.Now, accepted); end
                method.advance();
                test.verifyEqual(method.Time.Now, 0.2*step, 'AbsTol', 1e-15);
            end
        end

        function nestedStrangFlowsKeepEvaluationEpochsAndAcceptedClocksSeparate(test)
            inner = mdemat.common.splitting.StrangIntegrator(factors={ ...
                mdemat.common.dae.structured.Exrk4Integrator(1), mdemat.common.dae.structured.Exrk4Integrator(1)});
            method = mdemat.common.splitting.StrangIntegrator(factors={ ...
                inner, mdemat.common.dae.structured.Exrk4Integrator(1)});
            method.setTimeStep(dt=0.2);
            method.update(0);
            value = method.step(S={{@(~, t) t, @(~, t) 2*t}, @(~, t) 3*t});
            test.verifyEqual(value, 3*0.2^2, 'AbsTol', 2e-14);
            test.verifyEqual(inner.Time.Now, 0);
            method.advance();
            test.verifyEqual(inner.Time, method.Time);
            test.verifyEqual(inner.Factors{1}.Time, method.Time);
        end

        function failedCustomSubflowRestoresTheCallbackEpoch(test)
            factor = mdemat.common.dae.structured.Exrk4Integrator(1);
            method = mdemat.common.splitting.StrangIntegrator(factors={factor});
            method.setTimeStep(dt=0.2);
            method.update(0);
            test.verifyError(@() method.factorStep(1, dt=0.05, startTime=0.1, ...
                fn=@injectedFailure), 'mdemat:test:InjectedOdeFailure');
            value = factor.step(S=@(~, t) t, dt=0.05);
            test.verifyEqual(value, 0.05^2/2, 'AbsTol', 1e-15);
            test.verifyEqual(factor.Time.Now, 0);
        end

        function splitHalfIntervalsCloseAtThePreparedFloatingEndpoint(test)
            cases = [0.02, 0.002; 0.04, 0.01; 0.04, 0.005];
            for row = 1:size(cases, 1)
                final = cases(row, 1);
                method = mdemat.common.splitting.StrangIntegrator(factors={ ...
                    mdemat.common.dae.structured.Exrk4Integrator(final), mdemat.common.dae.structured.Exrk4Integrator(final)});
                value = 0;
                while ~method.IsFinished
                    method.setTimeStep(dt=cases(row, 2));
                    method.update(value);
                    value = method.step(S={@(~) 1, @(~) 1});
                    method.advance();
                end
                test.verifyEqual(value, 2*final, 'AbsTol', 2e-15);
                test.verifyEqual(method.Time.Now, final);
            end
        end

        function adjacentDoubleMacroStepRetainsBothPositiveFormulaWeights(test)
            initial = 1e16;
            final = initial+2;
            left = mdemat.common.dae.structured.Exrk4Integrator(final);
            right = mdemat.common.dae.structured.Exrk4Integrator(final);
            clock = mdemat.common.execution.timeData(final, initial=initial);
            left.restoreTime(clock, 0); right.restoreTime(clock, 0);
            method = mdemat.common.splitting.StrangIntegrator(factors={left, right});
            method.setTimeStep(dt=2);
            method.update(0);
            value = method.step(S={@(~) 1, @(~) 1});
            test.verifyEqual(value, 4, 'AbsTol', 1e-14);
            test.verifyEqual(method.Time.Now, initial);
            method.advance();
            test.verifyTrue(method.IsFinished);
            test.verifyEqual(method.Time.Now, final);
        end
    end
end

function value = injectedFailure(varargin) %#ok<STOUT,INUSD>
error('mdemat:test:InjectedOdeFailure', 'Injected numerical owner failure.');
end
