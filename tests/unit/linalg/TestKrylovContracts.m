classdef TestKrylovContracts < matlab.unittest.TestCase
    methods (Test)
        function nativeResidualAndTrueResidualHaveSeparateDefinitions(test)
            A = [4,1;1,3]; b = [1;2];
            for method = ["gmres","bicgstab","pcg","minres","symmlq","bicgstabl","cgs","tfqmr"]
                [x,r] = mdemat.common.linalg.solveKrylov(A,b,method=method,tol=1e-12,maxIter=20);
                test.verifyTrue(r.converged,char(method));
                test.verifyEqual(x,A\b,AbsTol=1e-11);
                d = r.rhsReports(1);
                test.verifyEqual(d.trueResidualNorm,norm(b-A*x),AbsTol=eps);
                test.verifyNotEmpty(d.nativeResidualDefinition);
                test.verifyGreaterThan(d.operatorApplications,0);
                test.verifyTrue(isnan(d.totalIterations));
                if method ~= "gmres", test.verifyTrue(isnan(d.preconditionedRelativeResidual)); end
            end
        end
        function flexibleGmresSupportsComplexChangingRightActions(test)
            A = [4,1i,0;1,3,1;1i,0,2]; b = [1;2i;3];
            calls = 0;
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,method="fgmres", ...
                left=diag([2,3,4]),right=@right,variableRight=true, ...
                tol=1e-12,restart=3,maxIter=3);
            test.verifyTrue(r.converged);
            test.verifyEqual(x,A\b,AbsTol=1e-11);
            test.verifyEqual(r.totalIterations,calls);
            test.verifyEqual(r.rhsReports.iterationCountKind,'exact-count');
            function z = right(v,inner)
                calls = calls+1;
                z = v/(1+.1*inner.totalIteration);
            end
        end
        function explicitLeftRightCoordinatesRecoverPhysicalSolution(test)
            A = [3,1;0,2]; b = [1;2];
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,left=diag([1,4]), ...
                right=diag([2,3]),initial=[.1;.2],tol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,A\b,AbsTol=1e-11);
        end
        function nativeSideRecordsRespectTheMethodStructure(test)
            A = [4,1;1,3]; b = [1;2];
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,method="pcg",left=diag(diag(A)),tol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,A\b,AbsTol=1e-12);
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,method="bicgstab",right=diag(diag(A)),tol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,A\b,AbsTol=1e-12);
        end
        function flexibleBreakdownDoesNotCertifyAnInconsistentSystem(test)
            [x,r] = mdemat.common.linalg.solveKrylov(zeros(2),ones(2,1), ...
                method="fgmres",tol=1e-12);
            test.verifyFalse(r.converged); test.verifyEqual(x,zeros(2,1));
            test.verifyEqual(r.rhsReports.terminationReason,'breakdown');
        end
        function finiteHugeRhsHasAFiniteFlexibleSolution(test)
            A = 1e308*eye(2); b = [1e308;1e308];
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,method="fgmres",tol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,ones(2,1),AbsTol=2e-14);
            test.verifyEqual(r.rhsReports.residualVectorNormalizationScale,1e308);
            test.verifyLessThanOrEqual(r.relativeResidual,1e-12);
        end
        function aZeroLeftActionCannotHideTheOriginalResidual(test)
            [x,r] = mdemat.common.linalg.solveKrylov(eye(2),ones(2,1), ...
                method="fgmres",left=@(v)zeros(size(v),'like',v));
            test.verifyEqual(x,zeros(2,1)); test.verifyFalse(r.converged);
            test.verifyEqual(r.rhsReports.terminationReason,'invalidPreconditioner');
            test.verifyEqual(r.rhsReports.trueResidualNorm,sqrt(2));
        end
        function callbackExceptionsRetainTheirOriginalIdentity(test)
            test.verifyError(@()mdemat.common.linalg.solveKrylov(@fail,ones(2,1)), ...
                'caller:ModelFailure');
            function value = fail(~)
                value = [];
                error('caller:ModelFailure','An intentional model failure.');
            end
        end
        function finiteWorkspaceBudgetIsCheckedBeforeAnIteration(test)
            calls = 0;
            test.verifyError(@()mdemat.common.linalg.solveKrylov(@action,ones(100,1), ...
                method="fgmres",maxBytes=100),'mdemat:linalg:WorkspaceBudget');
            test.verifyEqual(calls,0);
            function y = action(x), calls = calls+1; y = x; end
        end
        function exactZeroToleranceRejectsARealNonzeroResidual(test)
            A = [3,1;1,7]; b = [1;2];
            [x,r] = mdemat.common.linalg.solveKrylov(A,b,tol=0,maxIter=1,restart=1);
            test.verifyGreaterThan(norm(A*x-b),0); test.verifyFalse(r.converged);
            test.verifyEqual(r.rhsReports.requestedTolerance,0);
            test.verifyGreaterThan(r.rhsReports.effectiveKrylovTolerance,0);
        end
        function variableLeftAndNativeFlexiblePretenceAreRejected(test)
            test.verifyError(@()mdemat.common.linalg.solveKrylov(eye(2),ones(2,1), ...
                variableRight=true,right=@(v,~)v),'mdemat:linalg:VariablePreconditioner');
            test.verifyError(@()mdemat.common.linalg.solveKrylov(eye(2),ones(2,1), ...
                method="pcg",left=eye(2),right=eye(2)),'mdemat:linalg:PreconditionerCompatibility');
        end
        function phiBudgetAndSingularIdentitiesAreIndependent(test)
            test.verifyError(@()mdemat.common.linalg.expseq(eye(8),10,maxBytes=1000), ...
                'mdemat:linalg:ExponentialBudget');
            Z = [0,1;0,0]; phi = mdemat.common.linalg.expseq(Z,3);
            for k = 0:3
                exact = eye(2)/factorial(k)+Z/factorial(k+1);
                test.verifyEqual(phi{k+1},exact,AbsTol=5e-15);
            end
            phi = mdemat.common.linalg.expseq(single(0),2);
            test.verifyClass(phi{3},'single'); test.verifyEqual(phi{3},single(.5));
        end
    end
end
