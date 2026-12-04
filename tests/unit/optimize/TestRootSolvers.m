classdef TestRootSolvers < matlab.unittest.TestCase
    % Independent roots and failure oracles for the four stateless APIs.
    methods (Test)
        function fixedPointUsesItsMathematicalResidual(test)
            B = [.2,.1;0,.4]; c = [1;2];
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)B*x+c,zeros(2,1), ...
                fTol=1e-12,xTol=0,maxIter=100);
            test.verifyTrue(r.converged);
            test.verifyEqual(x,(eye(2)-B)\c,AbsTol=3e-12);
            test.verifyEqual(r.functionEvaluations,r.nlIter+1);
        end
        function tinyRelaxationCannotManufactureAFalseFixedPoint(test)
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)x+1,0, ...
                relaxation=1e-12,xTol=1e-10,fTol=1e-8);
            test.verifyFalse(r.converged);
            test.verifyEqual(r.terminationReason,'stagnation');
            test.verifyEqual(r.fNorm(end),1,AbsTol=eps);
            test.verifyEqual(x,1e-12);
        end
        function zeroBudgetChecksTheInitialResidual(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)x-2,2,maxIter=0,fTol=0);
            test.verifyEqual(x,2); test.verifyTrue(r.converged);
            test.verifyEqual(r.functionEvaluations,1); test.verifyEqual(r.nlIter,0);
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)x+1,0,maxIter=0);
            test.verifyEqual(x,0); test.verifyFalse(r.converged);
            test.verifyEqual(r.terminationReason,'maxIterations');
        end
        function fixedPointDampingAndDivergenceHaveFiniteBudgets(test)
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)2-x,0,relaxation=.5,fTol=0);
            test.verifyTrue(r.converged); test.verifyEqual(x,1);
            [~,r] = mdemat.common.optimize.solveFixedPoint(@(x)3*x+1,0, ...
                divergenceFactor=2,divergenceIterations=2,maxIter=20,xTol=0);
            test.verifyEqual(r.terminationReason,'divergence');
            test.verifyLessThan(r.nlIter,20);
        end
        function backtrackingRetainsTheLastAcceptedPoint(test)
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x)x+1,0, ...
                lineSearch="backtracking",lineSearchOpts=struct('maxSteps',3));
            test.verifyEqual(x,0); test.verifyEqual(r.nlIter,0);
            test.verifyEqual(r.terminationReason,'lineSearchFailure');
            test.verifyEqual(r.functionEvaluations,4);
        end
        function polynomialNewtonUsesAnalyticJacobian(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)x.^2-2,1, ...
                jacFun=@(x)2*x,fTol=1e-13,xTol=0);
            test.verifyTrue(r.converged); test.verifyEqual(x,sqrt(2),AbsTol=eps);
            test.verifyEqual(r.functionEvaluations,r.nlIter+1);
            test.verifyEqual(r.jacobianEvaluations,r.nlIter);
        end
        function finalPermittedNewtonUpdateIsTested(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)3*x-6,0, ...
                jacobian=3,maxIter=1,fTol=0);
            test.verifyEqual(x,2); test.verifyTrue(r.converged); test.verifyEqual(r.nlIter,1);
        end
        function scaledNewtonRecoversTheSamePhysicalRoot(test)
            Dx = [1e6;1e-6]; Df = [1e-8;1e8]; A = [3,1;1,4]; target = [1;-2];
            F = @(x) Df.*(A*(x./Dx)-A*target);
            J = (Df.*A)./Dx.';
            [x,r] = mdemat.common.optimize.solveNewton(F,zeros(2,1), ...
                jacobian=J,variableScale=Dx,residualScale=Df,fTol=1e-12,xTol=0);
            test.verifyTrue(r.converged);
            test.verifyEqual(x./Dx,target,AbsTol=1e-12);
            test.verifyLessThan(r.scaledFNorm(end),1e-12);
        end
        function relativeCriterionUsesThisCallInitialResidual(test)
            [x,r] = mdemat.common.optimize.solveFixedPoint(@(x).5*x,8, ...
                fTol=0,relativeTolerance=.125,xTol=0,maxIter=3);
            test.verifyTrue(r.converged); test.verifyEqual(x,1);
            test.verifyEqual(r.nlIter,3);
        end
        function exactZeroAndHugeFiniteResidualAreNotConfused(test)
            huge = .8*realmax;
            [~,r] = mdemat.common.optimize.solveNewton(@(x)[huge;huge]+0*x,zeros(2,1), ...
                maxIter=0,fTol=1,relativeTolerance=.5);
            test.verifyFalse(r.converged);
            test.verifyEqual(r.fNorm,Inf);
            [~,r] = mdemat.common.optimize.solveFixedPoint(@(x)x+realmin,0,maxIter=0,fTol=0);
            test.verifyFalse(r.converged);
        end
        function historiesCanBeDisabledWithoutLosingCounts(test)
            [~,r] = mdemat.common.optimize.solveNewton(@(x)x.^2-2,1, ...
                jacFun=@(x)2*x,fTol=1e-12,storeHistory=false);
            test.verifyTrue(r.converged); test.verifyNumElements(r.fNorm,1);
            test.verifyGreaterThan(r.functionEvaluations,2);
            test.verifyEqual(r.functionEvaluations,r.nlIter+1);
        end
        function frozenJacobiansAreLocalToOneCall(test)
            [x,a] = mdemat.common.optimize.solveNewton(@(x)x-1,0,jacobian=1,jacobianUpdate="frozen");
            [y,b] = mdemat.common.optimize.solveNewton(@(x)2*x-4,0,jacobian=2,jacobianUpdate="frozen");
            test.verifyEqual([x,y],[1,2]);
            test.verifyEqual([a.jacobianEvaluations,b.jacobianEvaluations],[0,0]);
            test.verifyEqual([a.jacobianRefreshes,b.jacobianRefreshes],[1,1]);
            test.verifyError(@()mdemat.common.optimize.solveNewtonKrylov(@(x)x-1,0, ...
                jacobianUpdate="frozen"),'mdemat:optimize:JacobianUpdate');
        end
        function armijoRequiresACurrentDerivative(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)x.^2-2,.1, ...
                jacFun=@(x)2*x,lineSearch="armijo",fTol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,sqrt(2),AbsTol=1e-12);
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)x-1,0,lineSearch="armijo"), ...
                'mdemat:optimize:UnsupportedArmijoSlope');
            test.verifyError(@()mdemat.common.optimize.solveFixedPoint(@(x).5*x,1,lineSearch="armijo"), ...
                'mdemat:optimize:UnsupportedArmijoSlope');
        end
        function nonlinearFailuresAreDistinctFromProtocolErrors(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)exp(x)+1,0,jacobian=1,maxIter=3, ...
                lineSearch="backtracking",lineSearchOpts=struct('maxSteps',3));
            test.verifyFalse(r.converged); test.verifyLessThanOrEqual(r.functionEvaluations,10);
            test.verifyTrue(isfinite(x));
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)[x;x],1), ...
                'mdemat:optimize:ResidualShape');
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)NaN*x,1), ...
                'mdemat:optimize:Residual');
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)double(x),single(1)), ...
                'mdemat:optimize:NumericClass');
        end
        function numericalJacobianReusesTheBaseEvaluation(test)
            [x,r] = mdemat.common.optimize.solveNewton(@(x)[2*x(1)-2;3*x(2)-6],zeros(2,1), ...
                maxIter=1,fTol=1e-10,mType="sparse");
            test.verifyTrue(r.converged); test.verifyEqual(x,[1;2],AbsTol=1e-10);
            test.verifyEqual(r.functionEvaluations,4);
            test.verifyEqual(r.jacobianNnz,2);
        end
        function jacobianBudgetPrecedesDenseAllocation(test)
            test.verifyError(@()mdemat.common.optimize.solveNewton(@(x)x-1,zeros(100,1), ...
                mType="dense",maxJacobianBytes=1000),'mdemat:optimize:JacobianBudget');
        end
    end
end
