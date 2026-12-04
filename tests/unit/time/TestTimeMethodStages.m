classdef TestTimeMethodStages < matlab.unittest.TestCase
    methods (Test)
        function publicMethodFamiliesRejectInconsistentCoefficientRecords(test)
            be=mdemat.common.ode.methodData("be");rk=mdemat.common.ode.methodData("exrk4");
            bdf=mdemat.common.ode.methodData("bdf3");
            test.verifyError(@()mdemat.common.ode.ExrkIntegrator(be),'mdemat:ode:InvalidTableau');
            test.verifyError(@()mdemat.common.ode.DirkIntegrator(rk),'mdemat:ode:InvalidTableau');
            test.verifyError(@()mdemat.common.ode.ImexrkIntegrator(be),'mdemat:ode:InvalidTableau');
            test.verifyError(@()mdemat.common.ode.BdfIntegrator(be),'mdemat:ode:InvalidTableau');
            test.verifyError(@()mdemat.common.dae.DirkIntegrator(bdf),'mdemat:ode:InvalidTableau');
            test.verifyError(@()mdemat.common.dae.BdfIntegrator(be),'mdemat:ode:InvalidTableau');
            forged=be;forged.Family="erk";forged.Name="exrk";
            test.verifyError(@()mdemat.common.ode.ExrkIntegrator(forged),'mdemat:ode:InvalidTableau');
            malformed=rk;malformed.Name="exrk";malformed.b=[1,2];
            test.verifyError(@()mdemat.common.ode.ExrkIntegrator(malformed),'mdemat:ode:InvalidTableau');
            malformed=rk;malformed.c(2)=NaN;
            test.verifyError(@()mdemat.common.ode.ExrkIntegrator(malformed),'mdemat:ode:InvalidTableau');
            malformed=rk;malformed.Name="exrk";malformed.AI=Inf;
            test.verifyError(@()mdemat.common.ode.ExrkIntegrator(malformed),'mdemat:ode:InvalidTableau');
            for entry=mdemat.common.ode.methodCatalog()
                method=mdemat.common.ode.createIntegrator(entry.Name);config=method.configuration();
                test.verifyEqual(config.Method.Family,entry.Family);test.verifyEqual(config.Method.Order,entry.Order);
            end
            for entry=mdemat.common.dae.methodCatalog()
                method=mdemat.common.dae.createIntegrator(entry.Name);config=method.configuration();
                test.verifyEqual(config.Method.Order,entry.Order);
            end
        end
        function concreteRkStageChangesTheActualFormulaAndGlobalOrder(test)
            h=.1;epsilon=.5;p=struct('Rhs',@(~,u)u);m=ShiftedRk4Probe(epsilon);
            m.initialize(p,1,0);u=m.advance(h);R4=1+h+h^2/2+h^3/6+h^4/24;
            difference=epsilon*(h^3/3+h^4/6+h^5/12);
            test.verifyEqual(u,R4+difference,AbsTol=3e-15);test.verifyEqual(m.Calls,1:4);
            saved=m.snapshot();copy=ShiftedRk4Probe(epsilon);copy.restore(p,saved);
            test.verifyEqual(copy.advance(2*h),m.advance(2*h),AbsTol=4e-15);
            wrong=ShiftedRk4Probe(2*epsilon);
            test.verifyError(@()wrong.restore(p,saved),'mdemat:ode:InvalidSnapshot');
            errors=zeros(1,3);
            for k=1:3
                method=ShiftedRk4Probe(epsilon);u=method.solve(p,1,[0,1],dt=1/(16*2^(k-1)));
                errors(k)=abs(u-exp(1));
            end
            test.verifyGreaterThan(min(log2(errors(1:2)./errors(2:3))),1.8);
            test.verifyLessThan(max(log2(errors(1:2)./errors(2:3))),2.2);
        end
        function stageFailurePreservesAcceptedTupleAndSubflowsNeverCommit(test)
            p=struct('Rhs',@(~,u)u);m=ShiftedRk4Probe(.5,3);m.initialize(p,1,0);before=m.snapshot();
            test.verifyError(@()m.advance(.1),'mdemat:test:AdjustedStage');test.verifyEqual(m.snapshot(),before);
            method=mdemat.common.ode.Exrk4Integrator();method.initialize(struct('Linear',-1),2,0);before=method.snapshot();
            [u,work]=method.applySubflow(struct('Linear',-1),3,1e16,1,[]);
            test.verifyTrue(isfinite(u));test.verifyEqual(method.snapshot(),before);test.verifyEqual(work.Times,1e16);
        end
        function selectedImplicitStageUsesRealLinearAndNonlinearOverrides(test)
            h=.1;gamma=1-sqrt(2)/2;m=DenseSecondSdirkProbe();
            m.initialize(struct('Mass',3,'Linear',-2),1,0);u=m.advance(h);
            y1=3/(3+2*h*gamma);k1=-2*y1/3;y2=3*(1+h*(1-gamma)*k1)/(3+2*h*gamma);
            test.verifyEqual(full(u),y2,AbsTol=3e-15);test.verifyEqual(m.LinearCalls,1);
            p=struct('Rhs',@(~,u)-u.^2,'NonlinearTolerance',1e-13);m=DenseSecondSdirkProbe();m.initialize(p,1,0);u=m.advance(h);
            y1=2/(1+sqrt(1+4*h*gamma));base=1-h*(1-gamma)*y1^2;y2=2*base/(1+sqrt(1+4*h*gamma*base));
            test.verifyEqual(full(u),y2,AbsTol=3e-12);test.verifyEqual(m.NonlinearCalls,1);
            bad=DenseSecondSdirkProbe(true);bad.initialize(p,1,0);before=bad.snapshot();
            test.verifyError(@()bad.advance(h),'mdemat:ode:NonlinearStageFailed');test.verifyEqual(bad.snapshot(),before);
        end
        function residualStageOverrideIsValidatedOutsideTheSolver(test)
            p=struct('Residual',@(t,y,d)d+y);h=.1;gamma=1-sqrt(2)/2;
            m=ResidualSdirkProbe();m.initialize(p,1,-1,0);u=m.advance(h);
            y1=1/(1+h*gamma);expected=(1-h*(1-gamma)*y1)/(1+h*gamma);
            test.verifyEqual(u,expected,AbsTol=3e-15);test.verifyEqual(m.Derivative,-u,AbsTol=3e-15);test.verifyEqual(m.Calls,2);
            before=m.snapshot();copy=ResidualSdirkProbe();copy.restore(p,before);
            test.verifyEqual(copy.advance(.2),m.advance(.2),AbsTol=3e-15);
            bad=ResidualSdirkProbe(true);bad.initialize(p,1,-1,0);before=bad.snapshot();
            test.verifyError(@()bad.advance(h),'mdemat:dae:StageFailed');test.verifyEqual(bad.snapshot(),before);
        end
        function completeStepAndBdfStartupRetainConcreteMethods(test)
            exact=ExactDecayBeProbe(2);u=exact.solve(struct('Linear',-2),1,[0,.4],dt=.1);
            test.verifyEqual(u,exp(-.8),AbsTol=4e-15);test.verifyEqual(exact.Calls,4);
            p=struct('Linear',-1);bdf=StartupBdf3Probe();bdf.initialize(p,1,0);bdf.advance(.1);saved=bdf.snapshot();
            test.verifyEqual(bdf.StarterCount,1);test.verifyEqual(bdf.LastStarter.Calls,3);
            copy=StartupBdf3Probe();copy.restore(p,saved);copy.advance(.2);bdf.advance(.2);
            test.verifyEqual(copy.StarterCount,1);test.verifyEqual(bdf.StarterCount,2);
            test.verifyEqual(copy.advance(.3),bdf.advance(.3),AbsTol=4e-15);
            test.verifyEqual(copy.StarterCount,1);test.verifyEqual(bdf.StarterCount,2);
        end
        function sameBeLabelDoesNotConflateThreeRecordGrammars(test)
            h=.1;p=struct('Mass',@(t)1+t);ordinary=mdemat.common.ode.BeIntegrator();
            [a,~,~]=ordinary.solve(p,1,[0,h],dt=h);test.verifyEqual(a,1,AbsTol=2e-15);
            product=mdemat.common.dae.structured.BeIntegrator(h);
            [b,r]=mdemat.common.dae.structured.integrateLinear(1,product,dt=h,mass=@(t)1+t);
            test.verifyEqual(b,1/(1+h),AbsTol=3e-15);
            old=r.Checkpoint.IntegratorState;old.schemaVersion=2;old=rmfield(old,'algorithm');old.method='BeIntegrator';
            policy=product.stagePolicy(0);names={'nnzTh','condTh','maxIter','tol','restart','recordHash','method','preconditioner','absoluteTolerance','luPivotTolerance'};
            oldPolicy=struct();for k=1:numel(names),oldPolicy.(names{k})=policy.(names{k});end
            old.linearSolvers.main=struct('version',4,'settings',oldPolicy);
            imported=mdemat.common.dae.structured.restoreIntegrator(old);test.verifyClass(imported,'mdemat.common.dae.structured.BeIntegrator');
            residual=mdemat.common.dae.BeIntegrator();problem=struct('Residual',@(t,y,d)(1+t)*d,'Jacobian',@(t,y,d)deal(0,1+t));
            c=residual.solve(problem,1,0,[0,h],dt=h);test.verifyEqual(c,a,AbsTol=2e-13);
            test.verifyError(@()ordinary.restore(p,residual.snapshot()),'mdemat:ode:InvalidSnapshot');
            test.verifyError(@()residual.restore(problem,ordinary.snapshot()),'mdemat:dae:InvalidSnapshot');
        end
        function complexNonholomorphicStagesUseExplicitRealCoordinates(test)
            h=.1;u0=1+2i;expected=1/(1+h)+2i/(1-h);
            ordinary=mdemat.common.ode.BeIntegrator();
            ordinary.initialize(struct('Rhs',@(~,u)-conj(u),'NonlinearTolerance',1e-12),u0,0);
            test.verifyEqual(ordinary.advance(h),expected,AbsTol=2e-11);
            residual=mdemat.common.dae.BeIntegrator();p=struct('Residual',@(~,u,d)d+conj(u),'Tolerance',1e-12);
            residual.initialize(p,u0,-conj(u0),0);test.verifyEqual(residual.advance(h),expected,AbsTol=2e-11);
            structured=mdemat.common.dae.structured.BeIntegrator(h);structured.NonlinearTolerance=1e-12;
            structured.setTimeStep(dt=h);structured.update(u0);
            test.verifyEqual(structured.step(M=1,F=@(u)-conj(u)),expected,AbsTol=2e-11);
        end
        function actualHeatConsumersRetainTheSelectedDerivedMethod(test)
            grid=mdemat.data.mesh.Grid.uniform([0,1],4);x=grid.Vertices{1}(:);u0=sin(pi*x);u0([1,end])=0;
            faces=[struct('Axis',1,'Side',"lower",'Alpha',1,'Beta',0,'Values',0), ...
                struct('Axis',1,'Side',"upper",'Alpha',1,'Beta',0,'Values',0)];
            h=.001;epsilon=.7;method=ShiftedRk4Probe(epsilon);
            solution=mdemat.application.parabolic.solveFiniteDifferenceHeat(grid,u0,2*h,faces,dt=h,integrator=method);
            L=16*(diag(-2*ones(3,1))+diag(ones(2,1),1)+diag(ones(2,1),-1));expected=u0(2:4);
            for k=1:2
                k1=L*expected;k2=L*(expected+h*k1/2+epsilon*h^2);
                k3=L*(expected+h*k2/2);k4=L*(expected+h*k3);
                expected=expected+h*(k1+2*k2+2*k3+k4)/6;
            end
            test.verifyEqual(solution.Values,[0;expected;0],AbsTol=2e-15);
            test.verifyEqual(method.Calls,repmat(1:4,1,2));test.verifyEqual(method.Time,2*h);
            mesh=mdemat.data.mesh.Grid({[0,.5,1]});
            space=mdemat.common.fem.Space(mesh,mdemat.common.fem.lagrangeElement("interval",1));
            method=ShiftedRk4Probe(epsilon);heat=mdemat.application.parabolic.HeatSolver(space,integrator=method);
            [solution,~]=heat.solve([0;1;0],h,dt=h);z=-12*h;
            independent=1+z+z^2/2+z^3/6+z^4/24+epsilon*(-12)*(h^3/3-12*h^4/6+144*h^5/12);
            test.verifyEqual(solution.Coefficients,[0;independent;0],AbsTol=4e-15);
            test.verifyEqual(method.Calls,1:4);test.verifyEqual(heat.Time,method.Time);
        end
        function stageInverseRolesRoundtripOnlyWithTrustedRuntimeBindings(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture).Folder;
            calls=0;A=diag([1.1,1.2]);initial=[1;2];
            policies={struct('method',"gmres",'preconditioner',"none",'tol',1e-12,'right',@inverse), ...
                struct('method',"gmres",'preconditioner',"none",'tol',1e-12,'M1',decomposition(A))};
            for j=1:numel(policies)
                original=mdemat.common.dae.structured.BeIntegrator(.3);original.reset(linOpts=policies{j});
                pending=original.snapshot(); % No A is available yet.
                test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(pending),'mdemat:ode:InvalidCheckpoint');
                target=mdemat.common.dae.structured.BeIntegrator(.3);target.reset(linOpts=policies{j});target.restore(pending);
                target.setTimeStep(dt=.1);target.update(initial);value=target.step(L=diag([-1,-2]));target.advance();
                test.verifyEqual(value,A\initial,AbsTol=2e-13);test.verifyGreaterThan(target.Solver.Report.preconditionerApplications,0);
                record=target.snapshot();test.verifyTrue(record.linearSolvers.main.Concrete.RequiresPrototype);
                test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(record),'mdemat:ode:InvalidCheckpoint');
                for extension=[".mat",".json"]
                    file=fullfile(folder,"stage-inverse"+j+extension);mdemat.utils.io.writeRecord(file,record);
                    decoded=mdemat.utils.io.readRecord(file);test.verifyEqual(decoded,record);
                    rebound=mdemat.common.dae.structured.BeIntegrator(.3);rebound.reset(linOpts=policies{j});rebound.restore(decoded);
                    rebound.setTimeStep(dt=.1);rebound.update(value);next=rebound.step(L=diag([-1,-2]));
                    test.verifyEqual(next,A\value,AbsTol=2e-13);test.verifyGreaterThan(rebound.Solver.Report.preconditionerApplications,0);
                end
            end
            test.verifyGreaterThan(calls,0);
            function y=inverse(v),calls=calls+1;y=A\v;end
        end
        function workspaceTagsAndConcreteStagePoliciesCannotDisagree(test)
            m=mdemat.common.dae.structured.BeIntegrator(.2);m.reset(linOpts=struct('method','gmres'));
            m.setTimeStep(dt=.1);m.update(1);m.step(L=-1);m.advance();saved=m.snapshot();
            bad=saved;bad.method='mdemat.common.dae.structured.FeIntegrator';
            test.verifyError(@()m.restore(bad),'mdemat:ode:InvalidCheckpoint');test.verifyEqual(m.snapshot(),saved);
            bad=saved;bad.linearSolvers.main.Policy.method="direct";
            test.verifyError(@()m.restore(bad),'mdemat:ode:InvalidCheckpoint');test.verifyEqual(m.snapshot(),saved);
        end
        function structuredResearchMethodRestoresOnlyThroughMatchingPrototype(test)
            m=StructuredRk4Probe(.3);m.setTimeStep(dt=.1);m.update(1);u=m.step(L=-1);m.advance();
            test.verifyEqual(m.Calls,4);saved=m.snapshot();
            test.verifyError(@()mdemat.common.dae.structured.restoreIntegrator(saved),'mdemat:ode:UnsupportedCheckpoint');
            copy=StructuredRk4Probe(.3);mdemat.common.dae.structured.restoreIntegrator(saved,prototype=copy);
            m.setTimeStep(dt=.1);copy.setTimeStep(dt=.1);m.update(u);copy.update(u);
            test.verifyEqual(copy.step(L=-1),m.step(L=-1),AbsTol=3e-15);test.verifyEqual(copy.Calls,4);
            m.advance();copy.advance();
            bad=saved;bad.acceptedStepSizes=-1;before=copy.snapshot();
            test.verifyError(@()copy.restore(bad),'mdemat:ode:InvalidCheckpoint');test.verifyEqual(copy.snapshot(),before);
        end
    end
end
