classdef TestApplicationObjectOwnership < matlab.unittest.TestCase
    % Mathematical outputs and unique state/cache ownership across repeated runs.
    methods (Test)
        function poissonOwnsReusableAssemblyAndFactorization(test)
            space=dgSpace();points=space.Element.Volume.Nodes;X=space.Mesh.collocate(points);
            for method=["ldg","pdg"]
                solver=mdemat.application.elliptic.createPoissonSolver(space,method=method);
                first=mdemat.application.elliptic.poissonProblem(-2,boundaryType="dirichlet",boundaryValue=@(x)x(1,:).^2);
                [u,r]=solver.solve(first);
                test.verifyEqual(space.eval(points,u.U),X(:).^2,AbsTol=3e-11);
                test.verifyEqual(space.eval(points,u.Q),2*X(:),AbsTol=3e-10);
                test.verifyFalse(r.ReusedAssembly);test.verifyFalse(r.ReusedFactorization);
                second=mdemat.application.elliptic.poissonProblem(0,boundaryType="dirichlet",boundaryValue=3);
                [u,r]=solver.solve(second);
                test.verifyEqual(space.eval(points,u.U),3*ones(numel(X),1),AbsTol=3e-11);
                test.verifyEqual(space.eval(points,u.Q),zeros(numel(X),1),AbsTol=3e-10);
                test.verifyTrue(r.ReusedAssembly);test.verifyTrue(r.ReusedFactorization);
                test.verifyEqual(solver.Status,"COMPLETED");test.verifyEqual(solver.Solution,u);
                solver.reset();test.verifyEqual(solver.Status,"UNPREPARED");
                [~,r]=solver.solve(second);test.verifyFalse(r.ReusedAssembly);
            end
        end

        function poissonFailureCannotExposeThePreviousProblemSolution(test)
            solver=mdemat.application.elliptic.createPoissonSolver(dgSpace());
            solver.solve(mdemat.application.elliptic.poissonProblem(0));
            test.verifyError(@()solver.solve(mdemat.application.elliptic.poissonProblem(1)), ...
                'mdemat:elliptic:IncompatiblePeriodicForce');
            test.verifyEqual(solver.Status,"FAILED");test.verifyEmpty(fieldnames(solver.Solution));
            test.verifyEqual(solver.Report.ErrorIdentifier,'mdemat:elliptic:IncompatiblePeriodicForce');
            [u,r]=solver.solve(mdemat.application.elliptic.poissonProblem(0));
            test.verifyTrue(r.Converged);test.verifyLessThan(norm(u.U),1e-12);
        end

        function poissonCallbacksCannotResetAnActiveSolve(test)
            solver=mdemat.application.elliptic.createPoissonSolver(dgSpace());
            problem=mdemat.application.elliptic.poissonProblem(@force);
            test.verifyError(@()solver.solve(problem),'mdemat:elliptic:Busy');
            solver.reset();test.verifyEqual(solver.Status,"UNPREPARED");
            function value=force(X)
                solver.reset();value=zeros(1,size(X,2));
            end
        end

        function poissonInvalidRuntimeClearsPreviousResultAndReleasesRunGuard(test)
            solver=mdemat.application.elliptic.createPoissonSolver(dgSpace());
            problem=mdemat.application.elliptic.poissonProblem(0);
            solver.solve(problem);
            test.verifyEqual(solver.Status,"COMPLETED");
            test.verifyError(@()solver.solve(problem,runtime=struct('Level',3)), ...
                'mdemat:execution:RuntimeSettings');
            test.verifyEqual(solver.Status,"FAILED");
            test.verifyEmpty(fieldnames(solver.Solution));
            test.verifyEqual(solver.Report.Status,'FAILED');
            test.verifyEqual(solver.Report.Stage,'Initialization');
            test.verifyEqual(solver.Report.ErrorIdentifier,'mdemat:execution:RuntimeSettings');
            test.verifyFalse(solver.Report.SolutionAvailable);
            [u,r]=solver.solve(problem);
            test.verifyTrue(r.Converged);test.verifyLessThan(norm(u.U),1e-12);
            test.verifyEqual(solver.Status,"COMPLETED");test.verifyEqual(solver.Solution,u);
        end

        function heatRepeatedRunsReuseSpatialWorkButResetTemporalMemory(test)
            space=h1Space();f=@(X)1+X(1,:,:).^2;
            initial=mdemat.common.fem.interpolateField(space,f);
            solver=mdemat.application.parabolic.HeatSolver(space,method="bdf3");
            [u,r]=solver.solve(initial,.03,source=-2,dirichlet=f,dt=.01,storeHistory=true);
            test.verifyEqual(u.U,initial,AbsTol=2e-9);test.verifyFalse(r.ReusedSpatialOperators);
            mass=solver.Mass;
            [v,s]=solver.solve(2*initial,.02,source=-4,dirichlet=@(X)2*f(X),dt=.01,storeHistory=true);
            test.verifyEqual(v.U,2*initial,AbsTol=2e-9);test.verifyTrue(s.ReusedSpatialOperators);
            test.verifyEqual(solver.Mass,mass);test.verifyEqual(solver.Time,.02,AbsTol=2e-16);
            test.verifyEqual(s.AcceptedSteps,2);test.verifyEqual(s.History.Time,[0;.01;.02],AbsTol=2e-16);
            test.verifyEqual(v.Constraints.P*solver.ReducedState+v.Constraints.g0,v.U,AbsTol=2e-14);
            solver.reset();test.verifyEmpty(solver.Time);test.verifyEmpty(solver.Mass);
        end

        function heatDynamicLiftPreservesEveryFieldAndPhysicalDerivative(test)
            space=h1Space();initial=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:).^2);
            solver=mdemat.application.parabolic.HeatSolver(space);
            [u,r,h]=solver.solve([initial,2*initial],.03,dt=.01,source=[-1,-2],storeHistory=true, ...
                dirichletTime=@(t,X)cat(4,t+X(1,:,:).^2,2*(t+X(1,:,:).^2)), ...
                dirichletTimeDerivative=@(~,X)cat(4,ones(size(X(1,:,:))),2*ones(size(X(1,:,:)))));
            expected=mdemat.common.fem.interpolateField(space,@(X).03+X(1,:,:).^2);
            test.verifyEqual(u.U,[expected,2*expected],AbsTol=3e-9);test.verifyTrue(r.Converged);
            test.verifyEqual(h.CoefficientShape,size(u.U));test.verifyEqual(size(solver.ReducedState,2),2);
        end

        function fullyPrescribedHeatHasAResultTimeWithoutInventingAnOde(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],1), ...
                mdemat.common.fem.lagrangeElement("interval",1));
            initial=mdemat.common.fem.interpolateField(space,@(X)X(1,:,:));
            solver=mdemat.application.parabolic.HeatSolver(space);
            [u,r]=solver.solve(initial,.02,source=1,dirichletTime=@(t,X)t+X(1,:,:), ...
                dirichletTimeDerivative=@(~,X)ones(size(X(1,:,:))));
            expected=mdemat.common.fem.interpolateField(space,@(X).02+X(1,:,:));
            test.verifyEqual(u.U,expected,AbsTol=2e-14);test.verifyEqual(r.Steps,0);
            test.verifyEqual(solver.Time,.02);test.verifyEmpty(solver.ReducedState);
        end

        function heatObserverCannotReenterAndFailureReleasesRunGuard(test)
            space=h1Space();initial=zeros(space.NGlobalDofs,1);
            solver=mdemat.application.parabolic.HeatSolver(space);
            test.verifyError(@()solver.solve(initial,.02,dt=.01,observer=@resetDuringRun), ...
                'mdemat:parabolic:Busy');
            test.verifyEqual(solver.Report.Status,'FAILED');
            test.verifyEqual(solver.Report.ErrorIdentifier,'mdemat:parabolic:Busy');
            [u,r]=solver.solve(initial,.02,dt=.01);
            test.verifyTrue(r.Converged);test.verifyEqual(u.U,initial,AbsTol=1e-14);
            function resetDuringRun(~,~)
                solver.reset();
            end
        end

        function heatPreparationCallbacksCannotReenterAnyPublicOperation(test)
            space=h1Space();initial=zeros(space.NGlobalDofs,1);
            for operation=["reset","solve","prepare"]
                reenter=true;
                solver=mdemat.application.parabolic.HeatSolver(space,density=@density);
                test.verifyError(@()solver.prepare(),'mdemat:parabolic:Busy');
                test.verifyEqual(solver.Status,"FAILED");test.verifyEmpty(solver.Mass);
                test.verifyEmpty(solver.Stiffness);test.verifyEmpty(fieldnames(solver.Solution));
                test.verifyEqual(solver.Report.Stage,'Assembly');
                test.verifyEqual(solver.Report.ErrorIdentifier,'mdemat:parabolic:Busy');
                reenter=false;solver.prepare();test.verifyEqual(solver.Status,"READY");
                [u,r]=solver.solve(initial,.02,dt=.01);
                test.verifyTrue(r.ReusedSpatialOperators);test.verifyTrue(r.Converged);
                test.verifyEqual(u.U,initial,AbsTol=1e-14);
            end
            function values=density(X)
                if reenter
                    switch operation
                        case "reset",solver.reset();
                        case "solve",solver.solve(initial,.02,dt=.01);
                        case "prepare",solver.prepare();
                    end
                end
                values=ones(size(X(1,:,:)));
            end
        end

        function heatPreparationCommitsMassAndStiffnessTogether(test)
            fail=true;solver=mdemat.application.parabolic.HeatSolver(h1Space(),coefficient=@coefficient);
            test.verifyError(@()solver.prepare(),'mdemat:test:CoefficientFailure');
            test.verifyEmpty(solver.Mass);test.verifyEmpty(solver.Stiffness);
            test.verifyEqual(solver.Status,"FAILED");test.verifyFalse(solver.Report.SolutionAvailable);
            fail=false;solver.prepare();
            test.verifyEqual(solver.Status,"READY");test.verifyNotEmpty(solver.Mass);
            test.verifyNotEmpty(solver.Stiffness);
            function values=coefficient(X)
                if fail,error('mdemat:test:CoefficientFailure','Reject the candidate stiffness.');end
                values=ones(size(X(1,:,:)));
            end
        end

        function diagnosticHistoryIsNotTheAcceptedTimeAuthority(test)
            state=mdemat.custom.execution.State();state.setDof('U',1);state.setHistory('time',[17,19]);
            method=mdemat.common.dae.structured.BeIntegrator([0,.2]);
            state.bindTimeSource(@()method.Time.Now);
            test.verifyEqual(state.AcceptedTime,0);
            method.setTimeStep(dt=.1);method.update(1);method.step(L=-1);method.advance();
            test.verifyEqual(state.AcceptedTime,.1);test.verifyEqual(state.History.time,[17,19]);
            record=state.snapshot();restored=mdemat.custom.execution.State.fromRecord(record);
            test.verifyEmpty(restored.AcceptedTime);test.verifyEqual(restored.History,state.History);
            test.verifyError(@()assignTime(state),'MATLAB:class:SetProhibited');
        end
    end
end

function space=dgSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4), ...
    mdemat.common.fem.orthotopeExpansion(1,2));
end

function space=h1Space()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.6,1]}), ...
    mdemat.common.fem.lagrangeElement("interval",2));
end

function assignTime(state)
state.AcceptedTime=1;
end
