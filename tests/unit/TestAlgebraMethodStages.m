classdef TestAlgebraMethodStages < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function malformedQrPermutationCannotSilentlyOverwriteCoefficients(test)
            factor=mdemat.common.linalg.factorLeastSquares(eye(2));factor.Permutation=[1;1];
            test.verifyError(@()mdemat.common.linalg.solveLeastSquaresFactor(factor,[2;3]),'mdemat:linalg:InvalidFactor');
            factor.Permutation=[1,1;0,0];
            test.verifyError(@()mdemat.common.linalg.solveLeastSquaresFactor(factor,[2;3]),'mdemat:linalg:InvalidFactor');
            factor=mdemat.common.linalg.factorLeastSquares(eye(2));factor.Q(1)=NaN;
            test.verifyError(@()mdemat.common.linalg.solveLeastSquaresFactor(factor,[2;3]),'mdemat:linalg:InvalidFactor');
        end
        function unmetLinearAccuracyIsNotAProofOfSingularity(test)
            previous=rng;cleanup=onCleanup(@()rng(previous));rng(1,'twister');
            A=randn(40)+10*eye(40);b=randn(40,1);
            test.assertEqual(rank(A),40);test.assertGreaterThan(rcond(A),1e-4);
            [x,r]=mdemat.common.optimize.solveNewton(@(v)A*v-b,zeros(40,1), ...
                jacobian=A,maxIter=1,fTol=1e-9,krylovOpts=struct('tol',0,'absoluteTolerance',0));
            test.verifyFalse(r.converged);test.verifyEqual(r.terminationReason,'linearFailure');
            test.verifyEqual(x,zeros(40,1));
        end
        function directFactorAndApplyOverridesReachRepeatedRhs(test)
            A=[4,1;1,3];solver=AlgebraDirectProbe(tol=1e-12);
            first=solver.solve(A=A,b=[1;2]);second=solver.solve(A=A,b=[3;4]);
            test.verifyEqual(first,A\[1;2],AbsTol=2e-14);test.verifyEqual(second,A\[3;4],AbsTol=2e-14);
            test.verifyEqual([solver.Factors,solver.Applies],[1,2]);
            solver.setLhs(sparse(A));solver.solve();test.verifyEqual(solver.Factors,2);
        end
        function nativePreparationAndQrStagesAreActualPaths(test)
            A=[4,1;1,3];solver=AlgebraGmresProbe(tol=1e-12,preconditioner="none");
            [x,r]=solver.solve(A=A,b=[1;2]);solver.solve(b=[3;4]);
            test.verifyEqual(x,A\[1;2],AbsTol=2e-14);test.verifyTrue(r.converged);test.verifyEqual(solver.Preparations,1);
            design=[1,0;1,1;1,4;1,20];qr=AlgebraQrProbe(design);b=[2;3;-1;8];
            x=qr.solve(b);qr.solve(2*b+1i);test.verifyEqual(x,design\b,AbsTol=3e-14);
            test.verifyEqual([qr.Factors,qr.Applies],[1,2]);test.verifyLessThan(norm(design'*(design*x-b)),3e-13);
        end
        function concreteNewtonAndFixedPointOverrideOnlyTheirUpdate(test)
            solver=AlgebraNewtonProbe(jacobian=1,maxIter=2,fTol=0,xTol=0);
            [x,r]=solver.solve(@(x)x-2,0);test.verifyEqual(x,1.5);test.verifyFalse(r.converged);
            test.verifyEqual([solver.Trials,solver.Notifications],[2,2]);test.verifyEqual(r.nlIter,2);test.verifyEqual(r.functionEvaluations,3);
            fp=AlgebraFixedPointProbe(maxIter=2,fTol=0,xTol=0);[x,r]=fp.solve(@(~)2,0);
            test.verifyEqual(x,1.5);test.verifyEqual(fp.Updates,2);test.verifyEqual(r.problemKind,'fixed-point');
        end
        function notificationFailureRetainsTheAlreadyAcceptedRootTuple(test)
            solver=AlgebraNewtonProbe(jacobian=1,maxIter=2,fTol=0,xTol=0);solver.FailNotification=true;
            test.verifyError(@()solver.solve(@(x)x-2,0),'mdemat:test:AfterAccepted');
            test.verifyEqual(solver.Solution,1);test.verifyEqual(solver.Residual,-1);
            test.verifyEqual(solver.Report.outerIterations,1);test.verifyEqual(solver.Status,"FAILED");
            solver.FailNotification=false;[x,~]=solver.solve(@(x)x+2,0);test.verifyEqual(x,-1.5);
        end
        function forcingAndFlexibleArnoldiAreIndependentlyReplaceable(test)
            solver=AlgebraForcingProbe(jvFun=@(v,x,~)2*x*v,fTol=1e-12);
            [x,r]=solver.solve(@(x)x.^2-2,1);test.verifyEqual(x,sqrt(2),AbsTol=1e-12);test.verifyTrue(r.converged);
            test.verifyGreaterThan(solver.ForcingCalls,0);test.verifyLessThanOrEqual(r.krylovStats.forcingRelativeTolerance,.05);
            A=[4,1i,0;1,3,1;1i,0,2];b=[1;2i;3];
            linear=AlgebraFlexibleProbe(tol=1e-12,restart=3,maxIter=3,preconditioner="none", ...
                right=@(v,inner)v/(1+.1*inner.totalIteration),variableRight=true);
            [x,r]=linear.solve(A=A,b=b);test.verifyEqual(x,A\b,AbsTol=1e-11);test.verifyTrue(r.converged);
            test.verifyEqual(linear.Orthogonalizations,r.totalIterations);
        end
        function allMethodPoliciesRestoreWithoutNativeFactors(test)
            A=[4,1;1,3];b=[1;2];
            for method=["direct","gmres","fgmres","pcg","minres","symmlq","bicgstab","bicgstabl","cgs","tfqmr"]
                solver=mdemat.common.linalg.createLinearSolver(A,method=method,tol=1e-12,preconditioner="none");solver.solve(b=b);
                record=mdemat.common.linalg.describeSolver(solver);restored=mdemat.common.linalg.restoreSolver(record);
                original=rmfield(record,'RequiresPrototype');original.Version=1;
                imported=mdemat.common.linalg.restoreSolver(original);test.verifyEqual(imported.identity(),solver.identity());
                test.verifyEqual(class(restored),class(solver));test.verifyEmpty(restored.Lhs);test.verifyFalse(restored.IsPrecomputed);
                test.verifyEqual(restored.solve(A=A,b=b),A\b,AbsTol=2e-13);
            end
        end
        function customPolicyRequiresItsExactTrustedPrototype(test)
            solver=AlgebraDirectProbe(tol=1e-12);record=solver.descriptor();
            test.verifyError(@()mdemat.common.linalg.restoreSolver(record),'mdemat:linalg:PolicyIdentity');
            restored=mdemat.common.linalg.restoreSolver(record,[],prototype=solver);
            test.verifyClass(restored,'AlgebraDirectProbe');restored.solve(A=[4,1;1,3],b=[1;2]);test.verifyEqual(restored.Factors,1);
            record.Identity.Class='untrusted.arbitrary';
            test.verifyError(@()mdemat.common.linalg.restoreSolver(record,[],prototype=solver),'mdemat:linalg:PolicyIdentity');
        end
        function directionProtocolFailsBeforeAnotherModelEvaluation(test)
            calls=0;solver=AlgebraNewtonProbe(jacobian=1);solver.InvalidDirection=true;
            test.verifyError(@()solver.solve(@model,0),'mdemat:optimize:DirectionShape');
            test.verifyEqual(calls,1);test.verifyEqual(solver.Solution,0);test.verifyEqual(solver.Residual,-2);
            function value=model(x),calls=calls+1;value=x-2;end
        end
        function complexDerivativeDomainIsDeclaredOrExplicitlyRealified(test)
            solver=mdemat.common.optimize.NewtonSolver(jacobian=1+1i);
            test.verifyError(@()solver.solve(@(z)(1+1i)*z-1,0),'mdemat:optimize:DerivativeDomain');
            solver=mdemat.common.optimize.NewtonSolver(jacobian=1+1i,derivativeDomain="complexLinear",fTol=1e-12);
            [z,r]=solver.solve(@(z)(1+1i)*z-1,0);test.verifyTrue(r.converged);test.verifyEqual(z,1/(1+1i),AbsTol=1e-14);
            F=@(z)conj(z)-(2-3i);[G,x0,unpack,scale]=mdemat.common.optimize.realifyResidual(F,1+1i,[2]);
            test.verifyEqual(scale,[2;2]);
            solver=mdemat.common.optimize.NewtonSolver(derivativeDomain="realified",residualScale=scale,fTol=1e-12);
            [x,r]=solver.solve(G,x0);test.verifyTrue(r.converged);test.verifyEqual(unpack(x),2+3i,AbsTol=1e-12);
            test.verifyLessThan(norm(F(unpack(x))),1e-12);
        end
        function reportsDoNotCaptureRuntimeInverseCallbacks(test)
            [~,report]=mdemat.common.linalg.solveKrylov([4,1;1,3],[1;2], ...
                method="fgmres",right=@(v,inner)v/(1+.1*inner.iteration),variableRight=true,tol=1e-12);
            test.verifyNotEmpty(jsonencode(report));
            test.verifyFalse(isfield(report.selection.OriginalPolicy,'right'));
            test.verifyEqual(report.selection.RuntimeInputs.Name,'right');
        end
        function scaledFiniteDifferenceNeverRequiresAnUnscaledOverflowingJv(test)
            M=1.3e308*(1+1i);F=@(z)M*z-M+.001*M*z;
            [G,x0,unpack,scale]=mdemat.common.optimize.realifyResidual(F,1,1.3e308);
            solver=mdemat.common.optimize.NewtonKrylovSolver(derivativeDomain="realified", ...
                fTol=1e-13,residualScale=scale,xTol=eps,differenceScheme="central4");
            [x,r]=solver.solve(G,x0);test.verifyTrue(r.converged);
            test.verifyEqual(unpack(x),1/1.001,AbsTol=3e-13);
            physical=F(unpack(x));test.verifyLessThan(norm([real(physical);imag(physical)]./scale),1e-13);
        end
        function preconditionerApplicationAndPolicyRebindingAreRealStages(test)
            solver=AlgebraPnkProbe(jvFun=@(v,x,~)2*x*v,fTol=1e-12, ...
                preconditioner=struct('side',"right",'right',1));
            [x,r]=solver.solve(@(x)x.^2-2,1);test.verifyTrue(r.converged);
            test.verifyEqual(x,sqrt(2),AbsTol=1e-12);test.verifyGreaterThan(solver.Applications,0);
            record=solver.descriptor();test.verifyTrue(record.RequiresPrototype);test.verifyNotEmpty(jsonencode(record));
            test.verifyError(@()mdemat.common.optimize.restoreSolver(record),'mdemat:optimize:PolicyIdentity');
            restored=mdemat.common.optimize.restoreSolver(record,prototype=solver);test.verifyClass(restored,'AlgebraPnkProbe');
            test.verifyEmpty(restored.Solution);test.verifyEqual(restored.identity(),solver.identity());
            [x,r]=restored.solve(@(x)x.^2-2,1);test.verifyTrue(r.converged);test.verifyEqual(x,sqrt(2),AbsTol=1e-12);
        end
        function builtinRootPoliciesAndRuntimeBindingsUseClosedCodecs(test)
            for factory={@()mdemat.common.optimize.FixedPointSolver(fTol=1e-12), ...
                    @()mdemat.common.optimize.NewtonSolver(jacobian=1), ...
                    @()mdemat.common.optimize.NewtonKrylovSolver(), ...
                    @()mdemat.common.optimize.PreconditionedNewtonKrylovSolver(preconditioner=struct('side',"right",'right',1))}
                original=factory{1}();record=original.descriptor();restored=mdemat.common.optimize.restoreSolver(record);
                test.verifyEqual(restored.identity(),original.identity());test.verifyEmpty(restored.Solution);
            end
            solver=mdemat.common.optimize.NewtonSolver(jacFun=@(x)2*x);record=solver.descriptor();
            test.verifyTrue(record.RequiresPrototype);test.verifyNotEmpty(jsonencode(record));
            restored=mdemat.common.optimize.restoreSolver(record,prototype=solver);
            test.verifyEqual(restored.Options.jacFun(3),6);
            record.Options.jacFun=@sin;
            test.verifyError(@()mdemat.common.optimize.restoreSolver(record,prototype=solver),'mdemat:optimize:InvalidPolicy');
        end
        function rebindingCannotPublishAnOldSuccessfulLinearSolution(test)
            solver=mdemat.common.linalg.DirectSolver(tol=1e-12);solver.solve(A=eye(2),b=[1;2]);
            solver.setRhs([3;4]);test.verifyEqual(solver.Status,"READY");test.verifyEmpty(solver.Solution);test.verifyEmpty(fieldnames(solver.Report));
            test.verifyTrue(solver.IsPrecomputed);test.verifyEqual(solver.solve(),[3;4]);
            solver.setLhs(2*eye(2));test.verifyEqual(solver.Status,"READY");test.verifyFalse(solver.IsPrecomputed);test.verifyEmpty(solver.Solution);
            test.verifyEqual(solver.solve(),[1.5;2]);solver.setOptions(struct('tol',1e-11));
            test.verifyEqual(solver.Status,"READY");test.verifyEmpty(solver.Solution);test.verifyEmpty(fieldnames(solver.Report));
        end
        function factorFailureRespectsTheExplicitMatrixBindBoundary(test)
            solver=AlgebraDirectProbe(tol=1e-12);solver.solve(A=eye(2),b=[1;2]);
            solver.FailFactor=true;solver.setLhs(2*eye(2));
            test.verifyError(@()solver.precompute(),'mdemat:test:FactorFailure');test.verifyEqual(solver.Lhs,2*eye(2));
            test.verifyFalse(solver.IsPrecomputed);test.verifyEmpty(solver.Decomp.data);test.verifyEmpty(solver.Solution);test.verifyEqual(solver.Status,"FAILED");
            solver.FailFactor=false;test.verifyEqual(solver.solve(),[.5;1]);
        end
        function zeroFieldAndZeroDimensionalKrylovProblemsRetainTheirMathematics(test)
            [x,r]=mdemat.common.linalg.solveKrylov(eye(3),zeros(3,0));
            test.verifySize(x,[3,0]);test.verifyTrue(r.converged);test.verifyEmpty(r.rhsReports);test.verifyEqual(r.operatorApplications,0);
            [x,r]=mdemat.common.linalg.solveKrylov(zeros(0),zeros(0,1),method="fgmres");
            test.verifySize(x,[0,1]);test.verifyTrue(r.converged);test.verifyEqual(r.relativeResidual,0);
        end
        function typedMatAndJsonRoundtripConcreteNumericPolicies(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            linear=mdemat.common.linalg.GmresSolver(tol=1e-12);nonlinear=mdemat.common.optimize.NewtonSolver(jacobian=2);
            records=struct('Linear',linear.descriptor(),'Root',nonlinear.descriptor());
            for extension=[".mat",".json"]
                file=fullfile(folder,"methods"+extension);mdemat.utils.io.writeRecord(file,records);
                decoded=mdemat.utils.io.readRecord(file);test.verifyEqual(decoded,records);
                restored=mdemat.common.linalg.restoreSolver(decoded.Linear);test.verifyEqual(restored.solve(A=2,b=6),3,AbsTol=1e-14);
                root=mdemat.common.optimize.restoreSolver(decoded.Root);test.verifyEqual(root.solve(@(x)2*x-6,0),3,AbsTol=1e-14);
            end
        end
        function runtimeInverseRolesRoundtripTypedDescriptorsAndRebindOnlyTrustedInputs(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            A=[4,1;1,3];b=[1;2];
            solvers={mdemat.common.linalg.GmresSolver(tol=1e-12,preconditioner="none",right=@(v)v./[4;3]), ...
                mdemat.common.linalg.GmresSolver(tol=1e-12,preconditioner="none",M1=decomposition(diag([4,3])))};
            for j=1:numel(solvers)
                prototype=solvers{j};record=prototype.descriptor();test.verifyTrue(record.RequiresPrototype);
                test.verifyError(@()mdemat.common.linalg.restoreSolver(record),'mdemat:linalg:PolicyIdentity');
                for extension=[".mat",".json"]
                    file=fullfile(folder,"inverse"+j+extension);mdemat.utils.io.writeRecord(file,record);
                    decoded=mdemat.utils.io.readRecord(file);test.verifyEqual(decoded,record);
                    restored=mdemat.common.linalg.restoreSolver(decoded,[],prototype=prototype);
                    [x,r]=restored.solve(A=A,b=b);test.verifyTrue(r.converged);
                    test.verifyGreaterThan(r.preconditionerApplications,0);
                    test.verifyLessThan(norm(A*x-b)/norm(b),1e-12);test.verifyEqual(x,A\b,AbsTol=2e-13);
                end
                [data,live]=mdemat.common.linalg.linearPolicyData(prototype.settings());test.verifyTrue(live);
                test.verifyError(@()mdemat.common.linalg.restoreSolverPolicy(data),'mdemat:linalg:PolicyIdentity');
                rebound=mdemat.common.linalg.restoreSolverPolicy(data,policyPrototype=prototype.settings());
                test.verifyEqual(rebound,prototype.settings());
            end
        end
        function matrixActionCannotReenterItsOwner(test)
            solver=mdemat.common.linalg.GmresSolver(preconditioner="none");
            test.verifyError(@()solver.solve(A=@action,b=ones(2,1)),'mdemat:linalg:ReentrantSolve');
            test.verifyEqual(solver.Status,"FAILED");test.verifyFalse(solver.Report.converged);
            function y=action(x),solver.reset();y=x;end
        end
    end
end
