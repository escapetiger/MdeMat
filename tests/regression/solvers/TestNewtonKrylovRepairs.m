classdef TestNewtonKrylovRepairs < matlab.unittest.TestCase
    methods (Test)
        function independentCallsHaveIndependentJacobianDefaults(test)
            [first,a]=mdemat.common.optimize.solveNewtonKrylov(@(x)x-1,0,useMatrix=true);
            [second,b]=mdemat.common.optimize.solveNewtonKrylov(@(x)2*x-4,0,useMatrix=true);
            test.verifyEqual([first,second],[1,2],AbsTol=1e-7);
            test.verifyEqual([a.convergedId,b.convergedId],[1,1]);
        end
        function finalPermittedUpdateChecksTheTrueResidual(test)
            [x,r]=mdemat.common.optimize.solveNewtonKrylov(@(x)x-2,0, ...
                useMatrix=true,jacFun=@(~)1,maxIter=1,fTol=1e-12);
            test.verifyEqual(x,2,AbsTol=1e-12);test.verifyEqual(r.convergedId,1);
        end
        function smallStepCannotCertifyANonexistentRoot(test)
            [x,r]=mdemat.common.optimize.solveNewtonKrylov(@(x)exp(1e6*x)+1,0, ...
                useMatrix=true,jacFun=@(x)1e6*exp(1e6*x),xTol=1e-5);
            test.verifyLessThan(r.convergedId,0);
            test.verifyGreaterThan(exp(1e6*x)+1,1);
        end
        function perturbationUsesTheActualFloatingClass(test)
            [x,r]=mdemat.common.optimize.solveNewtonKrylov(@(x)2*x-4,single(1),fTol=1e-6);
            test.verifyClass(x,'single');test.verifyEqual(x,single(2),AbsTol=single(1e-6));
            test.verifyEqual(r.convergedId,1);
        end
        function everyExistingKrylovMethodHasAnIndependentLinearOracle(test)
            A=[4,1;1,3];b=[1;2];
            for name=["gmres","bicgstab","pcg","minres","symmlq","bicgstabl","cgs","tfqmr"]
                [x,r]=mdemat.common.optimize.solveNewtonKrylov(@(x)A*x-b,zeros(2,1), ...
                    useMatrix=true,jacFun=@(~)A,krylov=name,fTol=1e-10, ...
                    krylovOpts=struct('tol',1e-12,'maxIt',30));
                test.verifyEqual(r.convergedId,1,char(name));
                test.verifyLessThan(norm(A*x-b),1e-10,char(name));
            end
        end
        function backtrackingIsBoundedAndPreservesLastAcceptedPoint(test)
            [x,r]=mdemat.common.optimize.solveNewtonKrylov(@(x)x.^2+1,0, ...
                useMatrix=true,jacFun=@(~)1,lineSearch="backtracking", ...
                lineSearchOpts=struct('maxSteps',4));
            test.verifyEqual(x,0);test.verifyEqual(r.convergedId,-4);
            test.verifyLessThanOrEqual(r.functionEvaluations,6);
        end
        function sharedKrylovReportsTrueResidualForEveryRhs(test)
            A=[4,1;1,3];b=[1,0;2,0];
            [x,r]=mdemat.common.linalg.solveKrylov(@(v)A*v,b,tol=1e-12);
            test.verifyTrue(r.converged);test.verifyEqual(A*x,b,AbsTol=1e-12);
            test.verifyEqual(numel(r.rhsReports),2);
            test.verifyTrue(isnan(r.rhsReports(1).backwardResidual));
            test.verifyEqual(r.rhsReports(2).relativeResidual,0);
        end
        function controlledLinearSettingsInvalidateCachedFactors(test)
            solver=mdemat.common.linalg.DirectSolver();
            solver.solve(A=eye(2),b=ones(2,1));
            solver.setOptions(struct('tol',1e-10));test.verifyFalse(solver.IsPrecomputed);
            solver.setLhs(2*eye(2));x=solver.solve();
            test.verifyEqual(x,ones(2,1)/2);
            settings=namedargs2cell(solver.settings());
            clone=mdemat.common.linalg.createLinearSolver([],settings{:});
            test.verifyEqual(clone.settings(),solver.settings());
        end
        function overflowingNormCannotCertifyAnInaccurateDirectSolve(test)
            b=.8*realmax*[1;1];
            matrices={[2,1;1,3],diag([3,7/3]),[3,1;1,5]};
            exercised=false;
            for k=1:numel(matrices)
                A=matrices{k};
                solver=mdemat.common.linalg.DirectSolver(tol=1e-14);
                [x,report]=solver.solve(A=A,b=b);
                r=b-A*x;
                pivot=max(abs(b));
                relative=norm(r/pivot)/norm(b/pivot);
                test.verifyEqual(report.relativeResidual,relative,AbsTol=eps*relative);
                if relative>1e-30
                    solver.setOptions(struct('tol',1e-30));
                    test.verifyError(@()solver.solve(),'mdemat:linalg:ConvergenceFailed');
                    exercised=true;
                end
            end
            test.verifyTrue(exercised,'A nonzero floating residual must exercise the strict criterion.');
            % Finite real and imaginary components may have an overflowing modulus.
            z=complex(.8*realmax,.8*realmax);
            solver=mdemat.common.linalg.DirectSolver();
            [x,report]=solver.solve(A=1,b=z);
            test.verifyEqual(x,z);test.verifyTrue(report.converged);
            test.verifyEqual(report.relativeResidual,0);
            test.verifyEqual(report.backwardResidual,0);
        end
    end
end
