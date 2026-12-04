classdef TestCommonOdeRepairs < matlab.unittest.TestCase
    % Independent mathematical and ownership regressions from the common audit.
    methods (Test)
        function nonlinearStepDoesNotRequireASolvableLinearPredictor(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            method.setTimeStep(dt=1); method.update(1);
            value = method.step(M=1, L=1, F=@(u) 1-u.^3);
            test.verifyEqual(value, 2^(1/3), AbsTol=2e-10);
            test.verifyLessThan(abs(value^3-2), 3e-11);
            test.verifyTrue(method.SolveReports{end}.Converged);
        end

        function implicitStateDependentLinearSlotMatchesNonlinearSlot(test)
            factories = {@mdemat.common.dae.structured.BeIntegrator, @mdemat.common.dae.structured.ImpIntegrator, ...
                @mdemat.common.dae.structured.Bdf2Integrator};
            for index = 1:numel(factories)
                first = factories{index}(0.1); second = factories{index}(0.1);
                first.setTimeStep(dt=0.1); second.setTimeStep(dt=0.1);
                first.update(1); second.update(1);
                value = first.step(L=@(u) -u.^2);
                control = second.step(F=@(u) -u.^3);
                test.verifyEqual(value, control, AbsTol=3e-11);
                if index ~= 2
                    test.verifyLessThan(abs(value+0.1*value^3-1), 3e-11);
                end
            end
        end

        function liveNonlinearSettingsRejectInvalidValues(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            test.verifyError(@() assignTolerance(method, Inf), 'MATLAB:validators:mustBeFinite');
            test.verifyError(@() assignTolerance(method, 0), 'MATLAB:validators:mustBePositive');
            test.verifyError(@() assignIterations(method, 1.5), 'MATLAB:validators:mustBeInteger');
            test.verifyError(@() assignIterations(method, NaN), 'MATLAB:validators:mustBeFinite');
        end

        function aFiniteSettingCannotCreateAnInfiniteScaledTolerance(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            method.NonlinearTolerance = realmax;
            method.setTimeStep(dt=0.1); method.update(2);
            test.verifyError(@() method.step(F=@(u) -u.^3), 'mdemat:ode:NonlinearStageFailed');
        end

        function bdfCoefficientsDoNotDependOnTimeUnits(test)
            factories = {@mdemat.common.dae.structured.Bdf2Integrator, @mdemat.common.dae.structured.Bdf3Integrator};
            alphas = {[-4/3, 1/3], [-18/11, 9/11, -2/11]}; betas = [2/3, 6/11];
            for index = 1:2
                for h = [1e-200, 1, 1e200]
                    method = factories{index}(10*h);
                    for accepted = 1:index
                        method.setTimeStep(dt=h); method.advance();
                    end
                    method.setTimeStep(dt=h);
                    test.verifyEqual(method.alpha, alphas{index}, AbsTol=8e-15);
                    test.verifyEqual(method.beta, betas(index), AbsTol=8e-15);
                end
            end
        end

        function bdf3StartupRetainsTheFullSaddlePointSystem(test)
            for startup = ["sdirk3", "legacy"]
                method = mdemat.common.dae.structured.Bdf3Integrator(0.3);
                method.Startup = startup;
                value = [0; -1];
                for index = 1:3
                    method.setTimeStep(dt=0.1); method.update(value);
                    value = method.step(M=1, L=0, P=1, A=1, B=0, C=0, S=1);
                    test.verifyEqual(value, [0; -1], AbsTol=4e-12);
                    method.advance();
                end
            end
        end

        function splitRejectsAliasedDescendantBeforeAnyClockChanges(test)
            shared = mdemat.common.dae.structured.FeIntegrator(1);
            inner = mdemat.common.splitting.StrangIntegrator(factors={shared, mdemat.common.dae.structured.FeIntegrator(1)});
            test.verifyError(@() mdemat.common.splitting.LieTrotterIntegrator(factors={inner, shared}), ...
                'mdemat:ode:AliasedFactors');
            test.verifyEqual(shared.Time.Now, 0); test.verifyEqual(inner.Time.Now, 0);
        end

        function splitFailureRestoresEveryTemporaryHistory(test)
            constructors = {@mdemat.common.splitting.LieTrotterIntegrator, @mdemat.common.splitting.StrangIntegrator};
            for index = 1:2
                first = mdemat.common.dae.structured.FeIntegrator(1); second = mdemat.common.dae.structured.FeIntegrator(1);
                split = constructors{index}(factors={first, second});
                split.setTimeStep(dt=0.1); split.update(2);
                before = {first.U0, second.U0};
                test.verifyError(@() split.step(fn={@(~,~) 3, @failFactor}), 'mdemat:test:FactorFailure');
                test.verifyEqual({first.U0, second.U0}, before);
                test.verifyEqual([first.Time.Now, second.Time.Now, split.Time.Now], [0, 0, 0]);
            end
        end

        function uncertifiedMultistepSplitRequiresAnExplicitOneStepFlow(test)
            split = mdemat.common.splitting.StrangIntegrator(factors={ ...
                mdemat.common.dae.structured.Bdf2Integrator(1), mdemat.common.dae.structured.Exrk4Integrator(1)});
            split.setTimeStep(dt=0.1); split.update(1);
            test.verifyError(@() split.step(L={-1, 0}), 'mdemat:ode:UnsupportedSplitFactor');
            value = split.step(fn={@(factor, options) factor.U0{1}*exp(-options.dt), []}, L={[], 0});
            test.verifyEqual(value, exp(-0.1), AbsTol=3e-15);
            test.verifyEqual(split.Factors{1}.U0{1}, 1);
        end

        function customSplitReceivesBothPhysicalEndpoints(test)
            intervals = zeros(0, 3);
            split = mdemat.common.splitting.StrangIntegrator(factors={ ...
                mdemat.common.dae.structured.FeIntegrator(1), mdemat.common.dae.structured.FeIntegrator(1)});
            split.setTimeStep(dt=0.2); split.update(1);
            value = split.step(fn={@flow, @(factor,~) factor.U0{1}});
            test.verifyEqual(intervals, [0, 0.1, 0.1; 0.1, 0.2, 0.1], AbsTol=eps);
            test.verifyEqual(value, exp(0.02), AbsTol=3e-15);
            test.verifyEqual(split.Time.Now, 0);
            function next = flow(factor, options)
                intervals(end+1,:) = [options.startTime, options.endTime, options.dt];
                next = factor.U0{1}*exp((options.endTime^2-options.startTime^2)/2);
            end
        end

        function corruptUsedHistoryIsRejectedAtRestore(test)
            method = mdemat.common.dae.structured.Bdf3Integrator(1);
            value = 1;
            for index = 1:3
                method.setTimeStep(dt=0.1); method.update(value);
                value = method.step(L=-1); method.advance();
            end
            good = mdemat.common.dae.structured.snapshotIntegrator(method);
            missing = good; missing.history{2} = [];
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(missing), 'mdemat:ode:InvalidCheckpoint');
            wrongAxes = good; wrongAxes.history{2} = [1; 2];
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(wrongAxes), 'mdemat:ode:InvalidCheckpoint');
            restored = mdemat.common.dae.structured.restoreIntegrator(good);
            test.verifyEqual(restored.U0, method.U0);
        end

        function uncertifiedTransferReactionIsRejectedButPureTransferRemains(test)
            constructors = {@mdemat.common.dae.structured.ImpIntegrator, @mdemat.common.dae.structured.Exrk4Integrator, ...
                @mdemat.common.dae.structured.Ars222Integrator};
            for index = 1:numel(constructors)
                method = constructors{index}(0.1);
                method.setTimeStep(dt=0.1); method.update(1);
                test.verifyError(@() method.step(M=mdemat.custom.sldg.transferEquation(@transfer), L=-0.4), 'mdemat:ode:UnsupportedTransferCoupling');
                value = method.step(M=mdemat.custom.sldg.transferEquation(@transfer), L=0);
                test.verifyEqual(value, exp(0.1), AbsTol=3e-14);
            end
        end

        function negativeEpochsSurviveConstructionAndNumericRestore(test)
            method = mdemat.common.dae.structured.BeIntegrator([-2, -1]);
            method.setTimeStep(dt=0.25); method.update(1);
            value = method.step(S=@(~, t) t);
            method.advance();
            test.verifyEqual(value, 1+0.25*(-1.75), AbsTol=eps);
            restored = mdemat.common.dae.structured.restoreIntegrator(mdemat.common.dae.structured.snapshotIntegrator(method));
            test.verifyEqual(restored.Time, method.Time);
            test.verifyEqual(restored.U0, method.U0);
        end
    end
end

function assignTolerance(method, value)
method.NonlinearTolerance = value;
end
function assignIterations(method, value)
method.NonlinearMaxIterations = value;
end
function value = failFactor(~, ~) %#ok<STOUT>
error('mdemat:test:FactorFailure', 'Deliberately failed later factor.');
end
function [lift, matrix] = transfer(to, from)
lift = 0; matrix = exp(to-from);
end
