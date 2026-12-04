classdef TestStructuredRuntimeWorkspaces < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function actualLinearCacheAndMassRollbackWithoutReconstruction(test)
            method=mdemat.common.dae.structured.BeIntegrator(.5);
            linear=mdemat.common.linalg.DirectSolver();linear.solve(A=sparse([3,1;1,2]),b=[1;2]);
            method.bindStageSolvers(linear);method.add([1;2]);method.setTimeStep(dt=.1);
            setRuntimeValues(method,struct('MLhs',speye(2),'MRhs',2*speye(2),'SolveReports',{{struct('Converged',true)}}));
            frame=method.captureWorkspace();cache=linear.Decomp;report=linear.Report;
            linear.solve(A=5*speye(2),b=[4;5]);method.advance();method.add([8;9]);setRuntimeValues(method,struct('MLhs',9*speye(2)));
            method.bindStageSolvers(mdemat.common.linalg.DirectSolver());method.restoreWorkspace(frame);
            test.verifySameHandle(method.Solver,linear);test.verifyTrue(linear.IsPrecomputed);
            test.verifyEqual(linear.Decomp,cache);test.verifyEqual(linear.Report,report);
            test.verifyEqual(method.Time,frame.Values.Time);test.verifyEqual(method.U0,{[1;2]});
            test.verifyEqual(method.MLhs,speye(2));test.verifyEqual(method.MRhs,2*speye(2));
            test.verifyEqual(method.SolveReports,frame.Values.SolveReports);
        end
        function pendingPolicyAndBdfConfigurationRemainDeclaredValues(test)
            method=mdemat.common.dae.structured.Bdf3Integrator(.5);
            frame=method.captureWorkspace();test.verifyTrue(isstruct(method.Solver));
            method.configureCoefficients(struct('alpha',[7,8,9],'beta',11));method.Startup="legacy";
            method.bindStageSolvers(mdemat.common.linalg.DirectSolver());method.restoreWorkspace(frame);
            test.verifyEqual(method.Solver,frame.Values.Solver.Value);
            test.verifyEqual(method.alpha,frame.Method.Parent.alpha);test.verifyEqual(method.beta,frame.Method.Parent.beta);
            test.verifyEqual(method.Startup,"sdirk3");test.verifyTrue(all(cellfun(@isempty,method.U0),'all'));
        end
        function rkFamiliesRetainTableauxStageDataAndActualAugmentCache(test)
            methods={mdemat.common.dae.structured.Exrk4Integrator(.5), ...
                mdemat.common.dae.structured.Sdirk2Integrator(.5),mdemat.common.dae.structured.Ars222Integrator(.5)};
            for k=1:numel(methods)
                method=methods{k};linear=mdemat.common.linalg.DirectSolver();linear.solve(A=2,b=3);
                method.bindStageSolvers(method.Solver,linear);frame=method.captureWorkspace();cache=linear.Decomp;
                linear.solve(A=4,b=7);method.bindStageSolvers(method.Solver,mdemat.common.linalg.DirectSolver());
                altered=method.captureWorkspace();
                if k<3,altered.Method.A(:)=9;altered.Method.K={7};
                else,altered.Method.AI(:)=8;altered.Method.KI={7};altered.Method.KE={8};end
                method.restoreWorkspace(altered);
                method.restoreWorkspace(frame);test.verifySameHandle(method.AugmentSolver,linear);test.verifyEqual(linear.Decomp,cache);
                if k<3,test.verifyEqual(method.A,frame.Method.A);test.verifyEqual(method.K,frame.Method.K);
                else,test.verifyEqual(method.AI,frame.Method.AI);test.verifyEqual(method.KI,frame.Method.KI);test.verifyEqual(method.KE,frame.Method.KE);end
            end
        end
        function laterNestedFactorFailureRollsBackEarlierFactorsAndCaches(test)
            a=mdemat.common.dae.structured.BeIntegrator(.5);b=mdemat.common.dae.structured.BeIntegrator(.5);c=mdemat.common.dae.structured.BeIntegrator(.5);
            a.add(1);b.add(2);c.add(3);linear=mdemat.common.linalg.DirectSolver();linear.solve(A=2,b=1);a.bindStageSolvers(linear);
            inner=mdemat.common.splitting.StrangIntegrator(factors={a,b});outer=mdemat.common.splitting.StrangIntegrator(factors={inner,c});
            frame=outer.captureWorkspace();a.add(7);b.add(8);c.add(9);linear.solve(A=4,b=3);cache=linear.Decomp;
            bad=frame;bad.Factors{2}.Workspace.Owner=mdemat.common.dae.structured.BeIntegrator(.5);
            test.verifyError(@()outer.restoreWorkspace(bad),'mdemat:ode:RuntimeWorkspace');
            test.verifyEqual(a.U0,{7});test.verifyEqual(b.U0,{8});test.verifyEqual(c.U0,{9});test.verifyEqual(linear.Decomp,cache);
            outer.restoreWorkspace(frame);test.verifyEqual(a.U0,{1});test.verifyEqual(b.U0,{2});test.verifyEqual(c.U0,{3});
            test.verifySameHandle(a.Solver,linear);test.verifyEqual(linear.Lhs,2);
        end
        function runtimeFramesHaveExactOwnerAffinity(test)
            a=mdemat.common.dae.structured.BeIntegrator(.5);b=mdemat.common.dae.structured.BeIntegrator(.5);
            frame=a.captureWorkspace();test.verifyError(@()b.restoreWorkspace(frame),'mdemat:ode:RuntimeWorkspace');
            c=mdemat.common.splitting.StrangIntegrator(factors={a});d=mdemat.common.splitting.StrangIntegrator(factors={b});
            frame=c.captureWorkspace();test.verifyError(@()d.restoreWorkspace(frame),'mdemat:ode:RuntimeWorkspace');
        end
        function declaredHooksCannotReenterTheirRuntimeOwner(test)
            method=RuntimeBeProbe();method.Cache=3;frame=method.captureWorkspace();
            method.Reenter="capture";test.verifyError(@()method.captureWorkspace(),'mdemat:ode:RunInProgress');
            method.Reenter="";method.Cache=7;method.Reenter="restore";
            test.verifyError(@()method.restoreWorkspace(frame),'mdemat:ode:RunInProgress');test.verifyEqual(method.Cache,7);
            method.restoreWorkspace(frame);test.verifyEqual(method.Cache,3);
        end
    end
end

function setRuntimeValues(method,values)
frame=method.captureWorkspace();
for name=fieldnames(values).',frame.Values.(name{1})=values.(name{1});end
method.restoreWorkspace(frame);
end
