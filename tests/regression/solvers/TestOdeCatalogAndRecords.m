classdef TestOdeCatalogAndRecords < matlab.unittest.TestCase
    methods (Test)
        function catalogConstructsEveryRetainedConcreteMethod(test)
            catalog = mdemat.common.dae.structured.methodCatalog();
            selected = isfinite([catalog.Order]) & [catalog.Family] ~= "split";
            test.assertEqual(sum(selected), 17);
            for entry = catalog(selected)
                method = mdemat.common.dae.structured.createIntegrator(entry.Name, [-1, 0]);
                test.verifyEqual(string(class(method)), "mdemat.common.dae.structured."+entry.ClassName);
                test.verifyEqual(method.Order, entry.Order);
                test.verifyEqual(method.Time.Initial, -1);
                other = mdemat.common.dae.structured.createIntegrator(entry.ClassName, [-1, 0]);
                test.verifyClass(other, class(method));
                record = mdemat.common.dae.structured.snapshotIntegrator(method);
                restored = mdemat.common.dae.structured.restoreIntegrator(record);
                test.verifyEqual(restored.Time, method.Time);
                test.verifyClass(restored, class(method));
            end
            test.verifyError(@() mdemat.common.dae.structured.createIntegrator("unregistered.constructor", 1), ...
                'mdemat:ode:UnknownMethod');
        end

        function genericTableauHasOneLiveAndRestoreShapeContract(test)
            method = mdemat.common.dae.structured.createIntegrator("exrk", 1, nStages=2);
            method.configureCoefficients(struct('A',[0,0;1,0],'b',[1/2,1/2],'c',[0,1]));
            record = mdemat.common.dae.structured.snapshotIntegrator(method);
            restored = mdemat.common.dae.structured.restoreIntegrator(record);
            restored.setTimeStep(dt=0.1); restored.update(1);
            test.verifyEqual(restored.step(L=-1), 1-0.1+0.1^2/2, AbsTol=eps);
            malformed = record; malformed.coefficients.A(1, 2) = 1;
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(malformed), 'mdemat:ode:InvalidCheckpoint');
            frame=method.captureWorkspace();frame.Method.A(1,2)=1;method.restoreWorkspace(frame);
            method.setTimeStep(dt=0.1);method.update(1);
            test.verifyError(@() method.step(L=-1), 'mdemat:ode:InvalidTableau');
        end

        function linearPolicyIsVersionedWithoutSavingItsFactorization(test)
            method = mdemat.common.dae.structured.Bdf3Integrator(1);
            policy = struct('nnzTh', 20, 'condTh', 1e6, 'maxIter', 55, ...
                'tol', 3e-9, 'restart', 7, 'recordHash', true, 'method', 'gmres', ...
                'preconditioner', 'none', 'absoluteTolerance', 4e-13, ...
                'luPivotTolerance', [0.02,0.0002]);
            method.reset(linOpts=policy);
            record = mdemat.common.dae.structured.snapshotIntegrator(method);
            test.verifyEqual(record.schemaVersion, 3);
            test.verifyEqual(record.linearSolvers.main.Format,'mdemat.stageLinearPolicy');
            test.verifyEqual(record.linearSolvers.main.Version,1);
            restored = mdemat.common.dae.structured.restoreIntegrator(record);
            test.verifyEqual(restored.stagePolicy(0),mdemat.common.linalg.linearSolverPolicy(policy));
            test.verifyEmpty(restored.Solver.Lhs);
            test.verifyEmpty(restored.Solver.LhsHash);
        end

        function bdfRecordCannotChangeTheFormulaHistoryAxes(test)
            method = mdemat.common.dae.structured.Bdf3Integrator(1);
            good = mdemat.common.dae.structured.snapshotIntegrator(method);
            bad = good; bad.coefficients.alpha = [1, 2, 3, 4];
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), 'mdemat:ode:InvalidCheckpoint');
            bad = good; bad.coefficients.beta = 0;
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), 'mdemat:ode:InvalidCheckpoint');
        end

        function emptyUnusedStartupSlotsAndSingleComplexPayloadRemainValid(test)
            method = mdemat.common.dae.structured.Bdf3Integrator(1);
            cold = mdemat.common.dae.structured.snapshotIntegrator(method);
            restored = mdemat.common.dae.structured.restoreIntegrator(cold);
            test.verifyEqual(restored.U0, cell(1, 3));
            method.update(single([1; 2i]));
            ready = mdemat.common.dae.structured.restoreIntegrator(mdemat.common.dae.structured.snapshotIntegrator(method));
            test.verifyClass(ready.U0{1}, 'single');
            test.verifyEqual(ready.U0, method.U0);
        end
    end
end
