classdef TestOptimizeConvergence < matlab.unittest.TestCase
    methods (Test)
        function newtonHasItsExpectedSimpleRootErrorReduction(test)
            initial = 1.5;
            exact = sqrt(2);
            errors = zeros(1,4);
            for steps = 0:3
                [x,~] = mdemat.common.optimize.solveNewton(@(x)x.^2-2,initial, ...
                    jacFun=@(x)2*x,maxIter=steps,fTol=0,xTol=0);
                errors(steps+1) = abs(x-exact);
            end
            quotient = errors(2:end)./errors(1:end-1).^2;
            test.verifyGreaterThan(quotient,.3);
            test.verifyLessThan(quotient,.4);
        end
        function sparseManufacturedRootAgreesAcrossAllNewtonEntries(test)
            n = 60; e = ones(n,1);
            A = spdiags([-e,3*e,-e],-1:1,n,n);
            answer = sin((1:n)'*pi/(n+1));
            source = A*answer+.1*answer.^3;
            F = @(x)A*x+.1*x.^3-source;
            J = @(x)A+spdiags(.3*x.^2,0,n,n);
            Jv = @(v,x,~)A*v+.3*x.^2.*v;
            [direct,a] = mdemat.common.optimize.solveNewton(F,zeros(n,1), ...
                jacFun=J,fTol=1e-11,xTol=0);
            [matrixFree,b] = mdemat.common.optimize.solveNewtonKrylov(F,zeros(n,1), ...
                jvFun=Jv,fTol=1e-11,xTol=0,krylovOpts=struct('tol',1e-10));
            P = struct('side',"right",'right',A);
            [preconditioned,c] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(F,zeros(n,1), ...
                jvFun=Jv,preconditioner=P,fTol=1e-11,xTol=0,krylovOpts=struct('tol',1e-10));
            test.verifyTrue(a.converged && b.converged && c.converged);
            for candidate = [direct,matrixFree,preconditioned]
                test.verifyLessThan(norm(candidate-answer,Inf),1e-10);
                test.verifyLessThan(norm(F(candidate)),1e-11);
            end
        end
        function tightMatrixFreeForcingUsesFourthOrderWithoutMaterialization(test)
            n = 100; e = ones(n,1);
            A = spdiags([-.5*e,2*e,-.5*e],-1:1,n,n);
            b = cos((1:n)'*pi/n); calls = 0;
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@evaluate,.1*e, ...
                fTol=1e-8,krylovOpts=struct('tol',1e-10,'restart',20,'maxIt',50));
            [oracle,a] = mdemat.common.optimize.solveNewton(@(x)A*x+.1*sin(x)-b,.1*e, ...
                jacFun=@(x)A+spdiags(.1*cos(x),0,n,n),fTol=1e-12);
            test.verifyTrue(r.converged && a.converged);
            test.verifyLessThan(norm(A*x+.1*sin(x)-b),1e-8);
            test.verifyEqual(x,oracle,AbsTol=1e-9);
            test.verifyTrue(any(r.differenceSchemesUsed == "central4"));
            test.verifyEqual(r.jacobianEvaluations,0); test.verifyEqual(r.jacobianNnz,0);
            test.verifyEqual(r.functionEvaluations,calls);
            test.verifyLessThanOrEqual(r.krylovStats.attainedForcingRatio,1e-10);
            function value = evaluate(point)
                calls = calls+1; value = A*point+.1*sin(point)-b;
            end
        end
        function binaryLinearRootRetainsItsExactlyRepresentableAnswer(test)
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)x-.5625,.125, ...
                differenceScheme="central4",fTol=1e-12,maxIter=1);
            test.verifyTrue(r.converged); test.verifyEqual(x,.5625);
            test.verifyEqual(r.nlIter,1);
        end
        function complexLargeScaleDifferencesMatchAnIndependentLinearRoot(test)
            matrix = (2+1i)*1e-100; exact = (2-3i)*1e100;
            initial = (1+1i)*1e100;
            residual = @(x)matrix*(x-exact);
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(residual,initial, ...
                variableScale=1e100,fTol=1e-10,xTol=0,derivativeDomain="complexLinear", ...
                krylovOpts=struct('tol',1e-10));
            test.verifyTrue(r.converged);
            test.verifyLessThan(norm((x-exact)/1e100),1e-10);
            test.verifyLessThan(norm(residual(x)),1e-10);
            test.verifyTrue(all(isfinite(x)));
            test.verifyEqual(r.jacobianEvaluations,0);
        end
        function relaxedFixedPointMatchesTheKnownIterationSpectrum(test)
            B = diag([.2,.6]); omega = .5; c = [1;2]; initial = zeros(2,1);
            exact = (eye(2)-B)\c;
            for steps = 1:5
                [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)B*x+c,initial, ...
                    relaxation=omega,maxIter=steps,fTol=0,xTol=0);
                expectedError = ((1-omega)*eye(2)+omega*B)^steps*(initial-exact);
                test.verifyEqual(x-exact,expectedError,AbsTol=5e-15);
                test.verifyEqual(r.nlIter,steps);
            end
        end
    end
end
