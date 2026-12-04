classdef TestCommonAlgorithmObjects < matlab.unittest.TestCase
    % Mathematical identities and state ownership of public algorithm objects.
    methods (Test)
        function polynomialInterpolationPreservesComplexTrailingFields(test)
            x=[.9;-.7;.2;-.1];q=[-.5;.2;.6];
            p=mdemat.common.interpolate.BarycentricInterpolator(x);
            samples=reshape([1+2*x,x.^3-2i*x,2-x.^2,3i+0*x],4,2,2);
            exact=reshape([1+2*q,q.^3-2i*q,2-q.^2,3i+0*q],3,2,2);
            test.verifyEqual(p.evaluate(samples,q),exact,AbsTol=2e-14);
            p.prepare(q);
            test.verifyEqual(p.evaluate(samples),exact,AbsTol=2e-14);
            empty=p.evaluate(samples,zeros(0,1));
            test.verifySize(empty,[0,2,2]);test.verifyEmpty(empty);
            test.verifyEqual(p.evaluate(samples,x),samples);
        end

        function explicitQueryCacheCommitsOnlyValidMaps(test)
            x=linspace(-1,1,8).';p=mdemat.common.interpolate.BarycentricInterpolator(x);
            test.verifyError(@()p.evaluate(x),'mdemat:interpolate:Unprepared');
            p.prepare([-.3;.4]);before=p.evaluate(x.^2);
            test.verifyError(@()p.prepare([0;NaN]),'mdemat:interpolate:Queries');
            test.verifyEqual(p.evaluate(x.^2),before);
            p.clearMap();test.verifyFalse(p.IsPrepared);
            test.verifyError(@()p.evaluate(x),'mdemat:interpolate:Unprepared');
            test.verifyEqual(p.evaluate(x.^2,single(.2)),.04,AbsTol=2e-8);
        end

        function cachedQrPreservesTheUnweightedLeastSquaresObjective(test)
            x=linspace(-1,1,15).';A=[ones(size(x)),x,x.^2];
            rhs=reshape([exp(x),sin(x)+1i*x,cos(x),x.^3],15,2,2);
            solver=mdemat.common.linalg.LeastSquaresSolver(A);
            [coefficients,report]=solver.solve(rhs);
            reference=reshape(A\reshape(rhs,15,[]),3,2,2);
            test.verifyEqual(coefficients,reference,AbsTol=3e-14);
            residual=A*reshape(coefficients,3,[])-reshape(rhs,15,[]);
            test.verifyLessThan(norm(A'*residual,'fro'),2e-13);
            test.verifyEqual(report.ResidualNorm,norm(residual,'fro'),AbsTol=1e-15);
            solver.setMatrix(A);solver.solve(rhs);
            test.verifyEqual(solver.Factorizations,1);
        end

        function qrMatrixReplacementIsAtomicAndResetReleasesFactors(test)
            A=[1,1;1,-1;2,0];solver=mdemat.common.linalg.LeastSquaresSolver(A);
            before=solver.solve([1;2;3]);
            test.verifyError(@()solver.setMatrix([1,1;2,2;3,3]),'mdemat:linalg:RankDeficient');
            test.verifyEqual(solver.solve([1;2;3]),before);
            test.verifyEqual(solver.Factorizations,1);
            solver.setMatrix(2*A);test.verifyEqual(solver.Factorizations,2);
            test.verifyEqual(solver.solve([1;2;3]),before/2,AbsTol=2e-15);
            solver.reset();test.verifyFalse(solver.IsPrepared);
            test.verifyError(@()solver.solve([1;2;3]),'mdemat:linalg:UnpreparedLeastSquares');
        end

        function nonlinearMethodsRetainTheirMathematicalContracts(test)
            fp=mdemat.common.optimize.FixedPointSolver( ...
                fTol=1e-12,xTol=0,maxIter=100);
            [x,info]=fp.solve(@(u).25*u+.75,0);
            test.verifyTrue(info.converged);test.verifyEqual(x,1,AbsTol=2e-12);
            root=@(u)[u(1)^2-2;u(2)^2-3];
            J=@(u)diag(2*u);
            direct=mdemat.common.optimize.NewtonSolver(jacFun=J,fTol=1e-12);
            [x,info]=direct.solve(root,[1;1]);
            test.verifyTrue(info.converged);test.verifyLessThan(norm(root(x)),1e-12);
            krylov=mdemat.common.optimize.NewtonKrylovSolver(jacFun=J,fTol=1e-12);
            [x,info]=krylov.solve(root,[1;1]);
            test.verifyTrue(info.converged);test.verifyLessThan(norm(root(x)),1e-12);
            preconditioned=mdemat.common.optimize.PreconditionedNewtonKrylovSolver( ...
                jacFun=J,fTol=1e-12,preconditioner=struct('side',"right",'right',@(v)v));
            [x,info]=preconditioned.solve(root,[1;1]);
            test.verifyTrue(info.converged);test.verifyLessThan(norm(root(x)),1e-12);
        end

        function repeatedNonlinearRunsCannotExposeAnOlderSolution(test)
            solver=mdemat.common.optimize.NewtonSolver(jacobian=1,fTol=1e-13);
            [first,~]=solver.solve(@(x)x-2,0);
            test.verifyEqual(first,2);test.verifyEqual(solver.Status,"CONVERGED");
            test.verifyError(@()solver.solve(@fail,0),'mdemat:test:RootCallbackFailure');
            test.verifyEqual(solver.Status,"FAILED");test.verifyEmpty(solver.Solution);
            test.verifyFalse(solver.Report.converged);
            [last,~]=solver.solve(@(x)x+3,0);
            test.verifyEqual(last,-3);test.verifyEqual(solver.Solution,last);
            solver.reset();test.verifyEqual(solver.Status,"READY");test.verifyEmpty(fieldnames(solver.Report));
            function value=fail(~) %#ok<STOUT>
                error('mdemat:test:RootCallbackFailure','Deliberate independent solve failure.');
            end
        end

        function nonlinearReentryCannotMutateAnActiveRun(test)
            solver=mdemat.common.optimize.NewtonSolver(jacobian=1);
            test.verifyError(@()solver.solve(@callback,0),'mdemat:optimize:ReentrantSolve');
            test.verifyEqual(solver.Status,"FAILED");test.verifyEmpty(solver.Solution);
            function value=callback(x)
                solver.reset();value=x;
            end
        end

        function invalidScaleFailsBeforeAnyUserCallback(test)
            calls=0;
            solver=mdemat.common.optimize.NewtonSolver(variableScale=[1;2;3]);
            test.verifyError(@()solver.solve(@callback,[0;0]),'mdemat:optimize:ScaleShape');
            test.verifyEqual(calls,0);test.verifyEqual(solver.Status,"FAILED");
            function value=callback(x)
                calls=calls+1;value=x;
            end
        end
    end
end
