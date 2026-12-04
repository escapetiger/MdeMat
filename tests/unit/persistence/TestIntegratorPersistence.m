classdef TestIntegratorPersistence < matlab.unittest.TestCase
    methods (Test)
        function variableStepBdfRetainsMassAndSolutionHistory(testCase)
            integrator = mdemat.common.dae.structured.Bdf3Integrator(0.5);
            integrator.reset(linOpts=struct('nnzTh',20,'condTh',1e8, ...
                'maxIter',127,'tol',2e-10,'restart',11));
            steps = [0.04, 0.07, 0.03, 0.06, 0.08];
            initial = [1; 2i];
            value = initial;
            for dt = steps(1:3), value = advanceBdf(integrator, value, dt); end
            record = mdemat.common.dae.structured.snapshotIntegrator(integrator);
            restored = mdemat.common.dae.structured.restoreIntegrator(record);
            testCase.verifyEqual(restored.Startup, integrator.Startup);
            policy=restored.stagePolicy(0);
            testCase.verifyEqual(policy.nnzTh,20);
            testCase.verifyEqual(policy.condTh,1e8);
            testCase.verifyEqual(policy,integrator.stagePolicy(0));
            testCase.verifyEmpty(restored.Solver.Lhs);
            testCase.verifyEqual(restored.U0, integrator.U0);
            testCase.verifyEqual(restored.MRhs, integrator.MRhs);
            testCase.verifyEqual(restored.AcceptedStepSizes, integrator.AcceptedStepSizes);
            testCase.verifyEqual(restored.Time.Next, restored.Time.Now);
            continued = value;
            for dt = steps(4:end)
                value = advanceBdf(integrator, value, dt);
                continued = advanceBdf(restored, continued, dt);
            end
            testCase.verifyEqual(continued, value, 'AbsTol', 2e-13);
            testCase.verifyEqual(continued, initial/(1+sum(steps)), 'AbsTol', 2e-13);
        end

        function recursiveSplitRestartMatchesUninterruptedTrajectory(testCase)
            for kind = {'lie', 'strang'}
                factors = {mdemat.common.dae.structured.BeIntegrator(0.5), ...
                    mdemat.common.dae.structured.Exrk4Integrator(0.5)};
                if strcmp(kind{1}, 'lie')
                    original = mdemat.common.splitting.LieTrotterIntegrator(factors=factors);
                else, original = mdemat.common.splitting.StrangIntegrator(factors=factors); end
                value = [1; 2i];
                for index = 1:3, value = advanceSplit(original, value); end
                record = mdemat.common.splitting.snapshotIntegrator(original);
                restored = mdemat.common.splitting.restoreIntegrator(record);
                testCase.verifyClass(restored, class(original));
                testCase.verifyEqual(restored.Time.Now, original.Time.Now);
                for index = 1:original.NFactors
                    testCase.verifyEqual(restored.Factors{index}.U0, original.Factors{index}.U0);
                    testCase.verifyEqual(restored.Factors{index}.Time.Now, ...
                        original.Factors{index}.Time.Now);
                end
                continued = value;
                for index = 1:4
                    value = advanceSplit(original, value);
                    continued = advanceSplit(restored, continued);
                end
                testCase.verifyEqual(continued, value, 'AbsTol', 2e-13);
                testCase.verifyEqual(restored.Time.Now, original.Time.Now);
            end
        end

        function allRegisteredConcreteMethodsAndSettingsReconstruct(testCase)
            factories = {@mdemat.common.dae.structured.BeIntegrator, @mdemat.common.dae.structured.FeIntegrator, ...
                @mdemat.common.dae.structured.Bdf2Integrator, @mdemat.common.dae.structured.Bdf3Integrator, ...
                @mdemat.common.dae.structured.EmpIntegrator, @mdemat.common.dae.structured.HeunIntegrator, ...
                @mdemat.common.dae.structured.Ssprk2Integrator, @mdemat.common.dae.structured.Ssprk3Integrator, ...
                @mdemat.common.dae.structured.Exrk4Integrator, @mdemat.common.dae.structured.ImpIntegrator, ...
                @mdemat.common.dae.structured.Sdirk2Integrator, @mdemat.common.dae.structured.Sdirk3Integrator, ...
                @mdemat.common.dae.structured.Sdirk4Integrator, @mdemat.common.dae.structured.Esdirk3Integrator, ...
                @mdemat.common.dae.structured.Ars111Integrator, @mdemat.common.dae.structured.Ars222Integrator, ...
                @mdemat.common.dae.structured.Ars443Integrator};
            for index = 1:numel(factories)
                original = factories{index}(1);
                original.NonlinearTolerance = 2e-9;
                original.NonlinearMaxIterations = 17;
                restored = mdemat.common.dae.structured.restoreIntegrator( ...
                    mdemat.common.dae.structured.snapshotIntegrator(original));
                testCase.verifyClass(restored, class(original));
                testCase.verifyEqual(restored.NonlinearTolerance, 2e-9);
                testCase.verifyEqual(restored.NonlinearMaxIterations, 17);
                singleton = factories{index}(0);
                testCase.verifyTrue(singleton.IsFinished);
                testCase.verifyEqual(singleton.Time.Now, 0);
                testCase.verifyEqual(singleton.Time.Count, 1);
            end
        end

        function unknownMethodsPhasesAndCorruptedQueuesAreRejected(testCase)
            record = mdemat.common.dae.structured.snapshotIntegrator(mdemat.common.dae.structured.Bdf2Integrator(1));
            bad = record; bad.method = 'arbitrary.class';
            testCase.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:UnsupportedCheckpoint');
            bad = record; bad.phase = 'inside-stage';
            testCase.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
            bad = record; bad.acceptedStepSizes = [-1, 0];
            testCase.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
            bad = record; bad.coefficients.Solver = 1;
            testCase.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
        end


    end
end

function value = advanceBdf(integrator, value, dt)
integrator.setTimeStep(dt=dt);
integrator.update(value);
value = integrator.step(M=@(t) (1+t)*speye(2));
integrator.advance();
end

function value = advanceSplit(integrator, value)
integrator.setTimeStep(dt=0.05);
integrator.update(value);
value = integrator.step(L={[0, 1; -1, 0], [-0.3, 0.4; 0, -0.7]});
integrator.advance();
end
