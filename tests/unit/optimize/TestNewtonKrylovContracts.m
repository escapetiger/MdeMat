classdef TestNewtonKrylovContracts < matlab.unittest.TestCase
    methods (Test)
        function insufficientLinearDirectionsAreRejected(test)
            A = diag(1:5); b = ones(5,1);
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)A*x-b,zeros(5,1), ...
                jvFun=@(v,~,~)A*v,krylovOpts=struct('tol',1e-12,'restart',1,'maxIt',1));
            test.verifyEqual(x,zeros(5,1)); test.verifyEqual(r.nlIter,0);
            test.verifyEqual(r.terminationReason,'linearFailure');
            test.verifyGreaterThan(r.krylovStats.attainedForcingRatio,1e-12);
        end
        function absoluteForcingToleranceCannotAcceptTheZeroDirection(test)
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)x-1,0, ...
                forcing=struct('absoluteTolerance',1));
            test.verifyEqual(x,0); test.verifyEqual(r.terminationReason,'linearAccuracyLimit');
            test.verifyEqual(r.functionEvaluations,1);
        end
        function explicitJvRetainsPhysicalCoordinates(test)
            Dx = [1e4;1e-4]; Df = [1e-6;1e6]; A = [3,1;1,4];
            F = @(x)Df.*(A*(x./Dx)-[1;2]);
            Jv = @(v,~,~)Df.*(A*(v./Dx));
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(F,zeros(2,1), ...
                jvFun=Jv,variableScale=Dx,residualScale=Df,fTol=1e-10, ...
                krylovOpts=struct('tol',1e-10));
            test.verifyTrue(r.converged); test.verifyEqual(x./Dx,A\[1;2],AbsTol=1e-10);
            test.verifyEqual(r.krylovStats.linearModelSource{end},'user-jv');
            test.verifyTrue(isnan(r.innerIterations));
        end
        function physicalAndWorkingResidualsAreRecordedIndependently(test)
            A = [1e12,1e12;1e-12,2e-12]; b = A*[1;2];
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)A*x-b,zeros(2,1), ...
                useMatrix=true,jacFun=@(~)A,equilibrate=true,reorderingMethod="none", ...
                maxIter=1,fTol=1e-12,krylovOpts=struct('tol',1e-10));
            test.verifyEqual(r.krylovStats.physicalLinearResidual(1),norm(A*x-b), ...
                AbsTol=max(1,norm(A*x-b))*1e-13);
            test.verifyTrue(isfield(r.krylovStats,'workingLinearResidual'));
            test.verifyTrue(isfield(r.krylovStats,'nativeRelativeResidual'));
        end
        function setupUpdatesOnlyAtDeclaredOuterBoundaries(test)
            calls = 0;
            p = struct('side',"right",'setup',@setup,'update',"once");
            [x,r] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(@(x)x.^2-2,1, ...
                jvFun=@(v,x,~)2*x*v,preconditioner=p,fTol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,sqrt(2),AbsTol=1e-12);
            test.verifyEqual(calls,1); test.verifyEqual(r.preconditionerSetups,1);
            function [prepared,state] = setup(ctx,previous)
                calls = calls+1;
                test.verifyEqual(ctx.outerIteration,1); test.verifyEmpty(previous);
                prepared = struct('left',[],'right',2*ctx.x);
                state = struct('setupPoint',ctx.x);
            end
        end
        function onceSetupJacobianAccessorKeepsItsOriginalPoint(test)
            observed = [];
            p = struct('side',"right",'setup',@setup,'update',"once");
            [x,r] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(@(x)x.^2-2,1, ...
                useMatrix=true,jacFun=@(x)2*x,preconditioner=p,fTol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,sqrt(2),AbsTol=1e-12);
            test.verifyGreaterThan(numel(observed),2);
            test.verifyEqual(observed,2*ones(size(observed)));
            function [prepared,state] = setup(ctx,~)
                prepared = struct('left',[],'right',@inverse); state = [];
                function z = inverse(v)
                    matrix = ctx.jacobian();
                    observed(end+1) = matrix;
                    z = matrix\v;
                end
            end
        end
        function flexibleRightPreconditionerIsAGenuineConsumer(test)
            A = [4,1,0;0,3,1;1,0,2]; b = [1;2;3];
            p = struct('side',"split",'left',diag([2,3,4]), ...
                'right',@(v,inner)v/(1+.1*inner.iteration),'variableRight',true);
            [x,r] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(@(x)A*x-b,zeros(3,1), ...
                jvFun=@(v,~,~)A*v,preconditioner=p,krylov="fgmres",fTol=1e-11, ...
                krylovOpts=struct('tol',1e-12,'restart',3,'maxIt',3));
            test.verifyTrue(r.converged); test.verifyEqual(x,A\b,AbsTol=1e-11);
            test.verifyGreaterThan(r.preconditionerApplications,0);
            test.verifyTrue(isfinite(r.innerIterations));
        end
        function legacyContextIsPreserved(test)
            contexts = 0;
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)2*x-4,0, ...
                useMatrix=true,jacFun=@(~)2,krylovOpts=struct('M1',@inverse,'userData',struct('value',7)));
            test.verifyTrue(r.converged); test.verifyEqual(x,2); test.verifyGreaterThan(contexts,0);
            function y = inverse(v,jacobian,point,data)
                contexts = contexts+1;
                test.verifyEqual(point,0); test.verifyEqual(data.value,7);
                y = jacobian(point)\v;
            end
        end
        function conflictsAndVariableNativePreconditionersAreRejected(test)
            F = @(x)x-1;
            test.verifyError(@()mdemat.common.optimize.solvePreconditionedNewtonKrylov(F,0), ...
                'mdemat:optimize:MissingPreconditioner');
            p = struct('side',"right",'right',@(v,~)v,'variableRight',true);
            test.verifyError(@()mdemat.common.optimize.solveNewtonKrylov(F,0,preconditioner=p), ...
                'mdemat:optimize:VariablePreconditioner');
            p = struct('side',"left",'left',1);
            test.verifyError(@()mdemat.common.optimize.solveNewtonKrylov(F,0,preconditioner=p, ...
                krylovOpts=struct('M1',1)),'mdemat:optimize:PreconditionerConflict');
        end
        function explicitUnrepresentablePerturbationHasAStableError(test)
            test.verifyError(@()mdemat.common.optimize.solveNewtonKrylov(@(x)x-1,1e10,epsilon=realmin), ...
                'mdemat:optimize:UnrepresentablePerturbation');
        end
        function declaredResidualNoiseCannotBeHiddenBySmallerDifferences(test)
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)x-1,0, ...
                residualNoise=1,differenceRelativeTolerance=1e-6,maxDifferenceRefinements=2);
            test.verifyEqual(x,0); test.verifyEqual(r.terminationReason,'differenceAccuracyLimit');
            test.verifyEqual(r.functionEvaluations,7);
        end
        function finiteDifferenceStepHalvingHasAnExplicitDiagnostic(test)
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)2*x-4,0, ...
                differenceCheck="stepHalving",fTol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,2,AbsTol=1e-12);
            test.verifyTrue(r.empiricalJvCheckPassed);
        end
        function eisenstatWalkerForcingUsesBoundedDeclaredParameters(test)
            [x,r] = mdemat.common.optimize.solveNewtonKrylov(@(x)x.^2-2,1, ...
                jvFun=@(v,x,~)2*x*v,forcing=struct('mode',"eisenstatWalker2"),fTol=1e-12);
            test.verifyTrue(r.converged); test.verifyEqual(x,sqrt(2),AbsTol=1e-12);
            test.verifyGreaterThanOrEqual(r.krylovStats.forcingRelativeTolerance,r.forcing.etaMin);
            test.verifyLessThanOrEqual(r.krylovStats.forcingRelativeTolerance,r.forcing.etaMax);
        end
    end
end
