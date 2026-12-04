classdef TestLinearRuntimeWorkspace < matlab.unittest.TestCase
    methods (Test)
        function restoresTheSameAcceptedBindingsFactorAndResult(test)
            solver=mdemat.common.linalg.DirectSolver(recordHash=true);
            A=[4,1;1,3];b=[1;2];expected=solver.solve(A=A,b=b);before=solver.captureWorkspace();
            solver.solve(A=2*A,b=3*b);solver.setOptions(struct('tol',1e-8));
            solver.restoreWorkspace(before);after=solver.captureWorkspace();
            test.verifyEqual(solver.Lhs,A);test.verifyEqual(solver.Rhs,b);
            test.verifyEqual(solver.Solution,expected);test.verifyTrue(solver.IsPrecomputed);
            test.verifyEqual(after.Values,before.Values);
            test.verifyEqual(solver.solve(),expected,AbsTol=2e-15);
        end
        function runtimeHooksCannotReenterTheLifecycle(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
            solver=RuntimeLinearProbe();solver.solve(A=2,b=6);saved=solver.captureWorkspace();
            solver.ReenterCapture=true;
            test.verifyError(@()solver.captureWorkspace(),'mdemat:linalg:ReentrantSolve');
            test.verifyEqual(solver.Solution,3);test.verifyTrue(solver.IsPrecomputed);
            solver.solve(A=4,b=8);current=solver.captureWorkspace();solver.ReenterRestore=true;
            test.verifyError(@()solver.restoreWorkspace(saved),'mdemat:linalg:ReentrantSolve');
            after=solver.captureWorkspace();test.verifyEqual(after.Values,current.Values);
            test.verifyEqual(solver.solve(),2);
        end
        function rejectsAnotherOwnerOrMalformedFieldsBeforeMutation(test)
            first=mdemat.common.linalg.DirectSolver();first.solve(A=eye(2),b=[1;2]);
            second=mdemat.common.linalg.DirectSolver();saved=first.captureWorkspace();
            test.verifyError(@()second.restoreWorkspace(saved),'mdemat:linalg:RuntimeWorkspace');
            broken=saved;broken.Values.Lhs(1,1)=NaN;
            test.verifyError(@()first.restoreWorkspace(broken),'mdemat:linalg:RuntimeWorkspace');
            broken=saved;broken.Values.Decomp=struct();
            test.verifyError(@()first.restoreWorkspace(broken),'mdemat:linalg:RuntimeWorkspace');
            test.verifyEqual(first.Lhs,eye(2));test.verifyEqual(first.Solution,[1;2]);
        end
    end
end
