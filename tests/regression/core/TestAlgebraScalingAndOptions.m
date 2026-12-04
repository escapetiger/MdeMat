classdef TestAlgebraScalingAndOptions < matlab.unittest.TestCase
    % Independent equation, storage and option-contract oracles.
    methods (Test)
        function compensatingScalesRetainRepresentableJacobianEntries(test)
            for numericClass = ["double","single"]
                exponent = 700;
                if numericClass == "single", exponent = 80; end
                for direction = [-1,1]
                    scale = cast(pow2(direction*exponent),numericClass);
                    diagonal = cast(pow2(-direction*exponent),numericClass);
                    for useComplex = [false,true]
                        phase = cast(1,numericClass);
                        if useComplex, phase = complex(phase,phase); end
                        J = diagonal*phase;
                        for storage = ["full","sparse"]
                            matrix = J;
                            if storage == "sparse", matrix = sparse(matrix); end
                            F = @(x) J*x-phase;
                            [x,report] = mdemat.common.optimize.solveNewton(F,cast(0,numericClass), ...
                                jacobian=matrix,residualScale=scale,variableScale=scale,derivativeDomain="complexLinear", ...
                                fTol=8*double(eps(numericClass))/double(scale),xTol=0,maxIter=3);
                            test.verifyTrue(report.converged,char(numericClass+"/"+storage));
                            test.verifyClass(x,char(numericClass));
                            test.verifyLessThanOrEqual(abs(x/scale-1),8*eps(numericClass));
                            test.verifyLessThanOrEqual(abs(F(x)),8*eps(numericClass));
                        end
                    end
                end
            end
        end

        function genuinelyUnrepresentableScaledJacobianIsRejected(test)
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)1e-200*x-1,0, ...
                jacobian=1e-200,residualScale=1e200,variableScale=1e-200,fTol=0), ...
                'mdemat:optimize:ScalingRange');
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)1e200*x-1,0, ...
                jacobian=1e200,residualScale=1e-200,variableScale=1e200,fTol=0), ...
                'mdemat:optimize:ScalingRange');
        end

        function reservedSparseCapacityCountsAgainstJacobianBudget(test)
            J = spalloc(100,100,10000); J(1:101:end) = 1;
            test.verifyGreaterThan(nzmax(J),nnz(J));
            F = @(x) J*x-ones(100,1);
            test.verifyError(@()mdemat.common.optimize.solveNewton(F,zeros(100,1), ...
                jacobian=J,maxJacobianBytes=5000),'mdemat:optimize:JacobianBudget');
            [x,report] = mdemat.common.optimize.solveNewton(F,zeros(100,1), ...
                jacobian=J,maxJacobianBytes=1e6,fTol=0);
            test.verifyTrue(report.converged);
            test.verifyEqual(x,ones(100,1));
            test.verifyGreaterThan(report.estimatedJacobianBytes,5000);
        end

        function coordinateDifferencesIgnoreUnrelatedLargeCoordinates(test)
            F = @(x)[x(1)-1e16;x(2)^2-4];
            [large,a] = mdemat.common.optimize.solveNewton(F,[1e16;1],fTol=1e-10,xTol=0);
            [ordinary,b] = mdemat.common.optimize.solveNewton(@(x)[x(1);x(2)^2-4], ...
                [0;1],fTol=1e-10,xTol=0);
            test.verifyTrue(a.converged && b.converged);
            test.verifyEqual(large(1),1e16);
            test.verifyEqual(large(2),2,AbsTol=1e-10);
            test.verifyEqual(large(2),ordinary(2));
            test.verifyEqual(a.nlIter,b.nlIter);
        end

        function flexibleBackendReportsRequestedZeroTolerance(test)
            [x,report] = mdemat.common.linalg.solveKrylov(1,1,method="fgmres",tol=0);
            test.verifyTrue(report.converged); test.verifyEqual(x,1);
            test.verifyEqual(report.rhsReports.requestedTolerance,0);
            test.verifyEqual(report.rhsReports.effectiveKrylovTolerance,0);
            [x,report] = mdemat.common.linalg.solveKrylov(eye(2),ones(2,1),method="fgmres",tol=0);
            actual = norm(ones(2,1)-x);
            test.verifyEqual(report.rhsReports.effectiveKrylovTolerance,0);
            test.verifyEqual(report.converged,actual==0);
        end

        function krylovIterationAliasNormalizesOnceAndRejectsConflict(test)
            F = @(x) 2*x-4; Jv = @(v,~,~) 2*v;
            [x,a] = mdemat.common.optimize.solveNewtonKrylov(F,0,jvFun=Jv, ...
                krylovOpts=struct('maxIter',2),fTol=1e-12);
            [y,b] = mdemat.common.optimize.solveNewtonKrylov(F,0,jvFun=Jv, ...
                krylovOpts=struct('maxIt',2,'maxIter',2),fTol=1e-12);
            test.verifyTrue(a.converged && b.converged); test.verifyEqual([x,y],[2,2]);
            test.verifyError(@()mdemat.common.optimize.solveNewtonKrylov(F,0, ...
                krylovOpts=struct('maxIt',2,'maxIter',3)), ...
                'mdemat:optimize:KrylovIterationConflict');
        end

        function fixedPointRejectsInactivePoliciesBeforeEvaluatingMapping(test)
            calls = 0;
            test.verifyError(@()mdemat.common.optimize.solveFixedPoint(@mapping,0, ...
                jacFun=@(~)1),'mdemat:optimize:OptionNotApplicable');
            test.verifyError(@()mdemat.common.optimize.solveFixedPoint(@mapping,0, ...
                damping=.5),'mdemat:optimize:OptionNotApplicable');
            test.verifyError(@()mdemat.common.optimize.solveFixedPoint(@mapping,0, ...
                krylovOpts=struct('maxIt',2)),'mdemat:optimize:OptionNotApplicable');
            test.verifyEqual(calls,0);
            function value = mapping(x), calls=calls+1; value=.5*x; end
        end

        function explicitInactiveDefaultsRetainFixedPointCompatibility(test)
            [x,report] = mdemat.common.optimize.solveFixedPoint(@(x).5*x,1, ...
                maxIter=1,fTol=0,xTol=0,jacFun=[],differenceScheme='AUTO', ...
                krylovOpts=struct('tol',1e-4),preconditioner=struct('side','NONE'), ...
                forcing=struct('eta',[]));
            test.verifyEqual(x,.5); test.verifyEqual(report.nlIter,1);
            test.verifyEqual(report.forcing.eta,1e-4);
        end

        function directNewtonRejectsUnusedPreconditionerAndIterationPolicies(test)
            F = @(x)x-1;
            test.verifyError(@()mdemat.common.optimize.solveNewton(F,0, ...
                preconditioner=struct('side',"left",'left',1)), ...
                'mdemat:optimize:OptionNotApplicable');
            test.verifyError(@()mdemat.common.optimize.solveNewton(F,0, ...
                krylovOpts=struct('maxIt',2)),'mdemat:optimize:OptionNotApplicable');
            test.verifyError(@()mdemat.common.optimize.solveNewton(F,0,relaxation=.5), ...
                'mdemat:optimize:OptionNotApplicable');
            [x,report] = mdemat.common.optimize.solveNewton(F,0,jacobian=1, ...
                krylovOpts=struct('tol',0,'absoluteTolerance',0),fTol=0);
            test.verifyTrue(report.converged); test.verifyEqual(x,1);
        end

        function inlinedInversePreservesOriginalCallbackFailure(test)
            test.verifyError(@()mdemat.common.linalg.solveKrylov(eye(2),ones(2,1), ...
                method="fgmres",right=@broken),'caller:InverseFailure');
            function value = broken(~)
                value=[];
                error('caller:InverseFailure','An intentional inverse callback failure.');
            end
        end
    end
end
