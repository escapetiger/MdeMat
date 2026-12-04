classdef TestApplicationTransactions < matlab.unittest.TestCase
    methods (TestClassSetup)
        function helpers(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function reusedLowRankProblemOwnsCurrentPhysicalMoment(test)
            A=[1,2,4;2,1,3;3,5,2;4,2,1];weights={ones(3,1),[1;2;4]};
            method=mdemat.application.radiation.LowRankTransportSolver(Scattering=1,MaxRank=1,RelativeTolerance=0);
            first=makeField(A,weights{1});method.solve(first,[0,0,0],weights{1},[0,0],.01);
            field=makeField(A,weights{2});[actual,report]=method.solve(field,[0,0,0],weights{2},[0,.01],.01);
            fresh=mdemat.application.radiation.LowRankTransportSolver(Scattering=1,MaxRank=1,RelativeTolerance=0);
            [expected,reference]=fresh.solve(field,[0,0,0],weights{2},[0,.01],.01);
            test.verifyEqual(actual.Field.materialize(),expected.Field.materialize(),AbsTol=3e-13);
            test.verifyEqual(method.Integrator.RightMoment,weights{2});
            test.verifyEqual(report.FinalMass,report.InitialMass,AbsTol=3e-13);
            test.verifyEqual(report.FinalMass,reference.FinalMass,AbsTol=3e-13);
        end
        function injectedMomentMethodIsNeverSilentlyReplaced(test)
            A=[1,2;2,1;3,2];w=[1;2];field=makeField(A,w);
            injected=mdemat.common.lowrank.EulerRetractionIntegrator(leftMoment=ones(3,1)/3, ...
                rightMoment=ones(2,1),preserveMoment=true);
            solver=mdemat.application.radiation.LowRankTransportSolver(integrator=injected);
            test.verifyError(@()solver.solve(field,[0,0],w,[0,.01],.01),'mdemat:radiation:IntegratorBinding');
            test.verifySameHandle(solver.Integrator,injected);test.verifyEmpty(fieldnames(solver.Solution));
        end
        function nonfiniteRecoveredHeatFieldNeverPublishes(test)
            space=scalarSpace();method=InvalidHeatRecoveryProbe(space);
            test.verifyError(@()method.solve(zeros(space.NGlobalDofs,1),.1,dt=.1), ...
                'mdemat:application:InvalidCandidate');
            test.verifyEqual(method.Status,"FAILED");test.verifyEmpty(fieldnames(method.Solution));
        end
        function nonfiniteRecoveredPrimalFieldNeverPublishes(test)
            method=InvalidPrimalRecoveryProbe(scalarSpace());
            test.verifyError(@()method.solve(0),'mdemat:application:InvalidCandidate');
            test.verifyEqual(method.Status,"FAILED");test.verifyEmpty(fieldnames(method.Solution));
        end
        function finalRecoveryCannotChangeAxesOrDropPhysicalFields(test)
            for defect=["shape","missing","inconsistent"]
                method=InvalidPrimalRecoveryProbe(scalarSpace(),defect);
                test.verifyError(@()method.solve(2),'mdemat:application:InvalidCandidate');
                test.verifyEqual(method.Status,"FAILED");
                test.verifyEmpty(fieldnames(method.Solution));
            end
        end
        function invalidHistoricalRecoveryCannotPublishAnOtherwiseValidEndpoint(test)
            space=scalarSpace();method=HistoryHeatRecoveryProbe(space);
            initial=zeros(space.NGlobalDofs,1);
            valid=method.solve(initial,.1,source=1,dt=.1);
            test.verifyTrue(all(isfinite(valid.U),'all'));
            test.verifyGreaterThan(norm(valid.U),0);
            test.verifyError(@()method.solve(initial,.1,source=1,dt=.1,storeHistory=true), ...
                'mdemat:application:InvalidCandidate');
            test.verifyEqual(method.Time,.1,AbsTol=2e-15);
            test.verifyEqual(method.Status,"FAILED");test.verifyEmpty(fieldnames(method.Solution));
            again=method.solve(initial,.1,source=1,dt=.1);
            test.verifyEqual(again.U,valid.U,AbsTol=2e-13);
        end
        function invalidMixedFluxIsRejectedEvenWithValidPressure(test)
            mesh=mdemat.data.mesh.Triangulation([0,0;1,0;0,1],[1,2,3]);
            flux=mdemat.common.fem.Space(mesh,mdemat.common.fem.raviartThomasElement('triangle',0));
            pressure=mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement('triangle',0));
            method=InvalidMixedFluxProbe(flux,pressure);
            test.verifyError(@()method.solve(0),'mdemat:application:InvalidCandidate');
            test.verifyEmpty(fieldnames(method.Solution));
        end
    end
end
function field=makeField(A,w)
field=mdemat.common.lowrank.compress(A,eye(size(A,2)),eye(size(A,2)), ...
    LeftMetric=speye(size(A,1))/size(A,1),RightMetric=spdiags(w,0,numel(w),numel(w)), ...
    Axes=["x","v"],RelativeTolerance=0);
end
function space=scalarSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),mdemat.common.fem.lagrangeElement('interval',1));
end
