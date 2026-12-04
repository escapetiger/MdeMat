classdef TestTimeIntegratorObjects < matlab.unittest.TestCase
    % Mathematical acceptance, ownership and lifecycle of time objects.
    methods (Test)
        function ordinaryObjectOwnsMulticolumnMassEvolution(test)
            M=[2,1;1,3];L=[-2,1;0,-3];u=[1,2;3,4];h=.1;
            problem=struct('Mass',M,'Linear',L);
            solver=mdemat.common.ode.createIntegrator("be");
            test.verifyEqual(solver.Status,"UNINITIALIZED");
            solver.initialize(problem,u,0);
            [v,info]=solver.advance(h);
            test.verifyEqual(v,(M-h*L)\(M*u),AbsTol=3e-14);
            test.verifyEqual(solver.State,v);test.verifyEqual(solver.Time,h);
            test.verifyEqual(solver.AcceptedSteps,1);test.verifyTrue(info.Accepted);
            record=solver.snapshot();test.verifyEmpty(record.MethodState.Cache);
        end

        function ordinaryVariableMassDoesNotBecomeAProductDerivative(test)
            solver=mdemat.common.ode.createIntegrator("be");
            solver.initialize(struct('Mass',@(t)1+t,'Source',@(t)1+0*t),0,0);
            for k=1:10,solver.advance(k/10);end
            expected=sum(.1./(1+(1:10)/10));
            test.verifyEqual(solver.State,expected,AbsTol=5e-15);
            test.verifyGreaterThan(abs(solver.State-.5),.1);
        end

        function repeatedSolveStartsAFreshRunAndKeepsMethodConfiguration(test)
            solver=mdemat.common.ode.createIntegrator("be");p=struct('Linear',-1);
            [a,r]=solver.solve(p,1,[0,.2],dt=.1);
            test.verifyEqual(a,1/1.1^2,AbsTol=2e-15);
            test.verifyEqual(r.AcceptedSteps,2);
            [b,r]=solver.solve(p,2,[3,3.1],dt=.1);
            test.verifyEqual(b,2/1.1,AbsTol=4e-15);test.verifyEqual(solver.Time,3.1);
            test.verifyEqual(solver.AcceptedSteps,1);test.verifyEqual(r.AcceptedSteps,1);
            solver.reset();test.verifyEmpty(solver.Time);test.verifyEmpty(solver.State);
            test.verifyEqual(solver.Method,"be");test.verifyEqual(solver.Status,"UNINITIALIZED");
        end

        function bdfSnapshotRestoreRetainsActualHistory(test)
            p=struct('Linear',-1);a=mdemat.common.ode.createIntegrator("bdf3");
            a.initialize(p,1,0,modelIdentity=struct('Case','decay'));
            a.advance(.1);a.advance(.2);saved=a.snapshot();
            b=mdemat.common.ode.createIntegrator("bdf3");
            b.restore(p,saved,modelIdentity=struct('Case','decay'));
            test.verifyEqual(b.snapshot(),saved);
            test.verifyEqual(b.advance(.3),a.advance(.3),AbsTol=3e-15);
            test.verifyEqual(b.AcceptedSteps,3);
        end

        function bdf3ObjectAttainsThirdOrderWithCertifiedStartup(test)
            errors=zeros(1,2);
            for k=1:2
                solver=mdemat.common.ode.createIntegrator("bdf3");
                y=solver.solve(struct('Linear',-1),1,[0,1],dt=.1/2^(k-1));
                errors(k)=abs(y-exp(-1));
            end
            test.verifyGreaterThan(log2(errors(1)/errors(2)),2.7);
        end

        function solveContinuationAndObserversUseTheOwnedAcceptedTuple(test)
            solver=mdemat.common.ode.createIntegrator("exrk4");seen=0;
            [~,r,saved]=solver.solve(struct('Linear',-1),1,[0,1],dt=.1, ...
                maxAcceptedSteps=3,observer=@observe,history=true);
            test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(solver.AcceptedSteps,3);
            test.verifyEqual(saved.Time,solver.Time);test.verifyEqual(saved.State,solver.State);
            [y,r]=solver.solve(struct('Linear',-1),1,[0,1],dt=.1,continuation=saved,observer=@observe);
            test.verifyEqual(r.Status,'COMPLETED');test.verifyEqual(solver.AcceptedSteps,10);
            test.verifyLessThan(abs(y-exp(-1)),4e-7);test.verifyGreaterThan(seen,10);
            function observe(event,payload)
                seen=seen+1;test.verifyEqual(solver.Time,event.Time);
                test.verifyEmpty(payload);
                test.verifyError(@()solver.reset(),'mdemat:ode:RunInProgress');
                test.verifyError(@()solver.advance(event.Time+1),'mdemat:ode:RunInProgress');
            end
        end

        function failedKernelDoesNotCommitTimeStateOrMethodHistory(test)
            fail=false;solver=mdemat.common.ode.createIntegrator("be");
            solver.initialize(struct('Rhs',@rhs),1,0);solver.advance(.1);saved=solver.snapshot();
            fail=true;test.verifyError(@()solver.advance(.2),'mdemat:test:TimeObjectRhs');
            test.verifyEqual(solver.snapshot(),saved);test.verifyEqual(solver.Status,"FAILED");
            fail=false;solver.advance(.2);test.verifyEqual(solver.Time,.2);
            function value=rhs(~,u)
                if fail,error('mdemat:test:TimeObjectRhs','Deliberate RHS failure.');end
                value=-u;
            end
        end

        function snapshotsRejectChangedModelMethodAndMissingHistory(test)
            a=mdemat.common.ode.createIntegrator("bdf2");p=struct('Linear',-1);
            a.initialize(p,1,0,modelIdentity=struct('Id',1));a.advance(.1);saved=a.snapshot();
            test.verifyError(@()a.restore(p,saved,modelIdentity=struct('Id',2)),'mdemat:ode:InvalidSnapshot');
            b=mdemat.common.ode.createIntegrator("be");
            test.verifyError(@()b.restore(p,saved,modelIdentity=struct('Id',1)),'mdemat:ode:InvalidSnapshot');
            bad=saved;bad.MethodState=[];
            test.verifyError(@()a.restore(p,bad,modelIdentity=struct('Id',1)),'mdemat:ode:InvalidContinuation');
            bad=saved;bad.MethodState.Times=.2;
            test.verifyError(@()a.restore(p,bad,modelIdentity=struct('Id',1)),'mdemat:ode:InvalidContinuation');
            test.verifyEqual(a.snapshot(),saved);
        end

        function daeObjectEnforcesConsistencyAndExposesDerivativeView(test)
            p=struct('Residual',@(t,y,d)[d(1)+y(1);y(2)-y(1)^2], ...
                'Jacobian',@(t,y,d)deal([1,0;-2*y(1),1],[1,0;0,0]));
            solver=mdemat.common.dae.createIntegrator("be");
            test.verifyError(@()solver.initialize(p,[1;1],[0;0],0),'mdemat:dae:InconsistentInitialData');
            solver.initialize(p,[1;1],[-1;-2],0);
            test.verifyEqual(solver.Derivative,[-1;-2]);
            y=solver.advance(.1);
            test.verifyEqual(y,[1/1.1;1/1.1^2],AbsTol=3e-12);
            test.verifyEqual(p.Residual(.1,y,solver.Derivative),[0;0],AbsTol=2e-12);
            test.verifyEqual(solver.Time,.1);test.verifyEqual(solver.AcceptedSteps,1);
        end

        function daeSnapshotsRestoreInitialAndMultistepDerivativeState(test)
            p=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            a=mdemat.common.dae.createIntegrator("bdf2");a.initialize(p,1,-1,0);
            b=mdemat.common.dae.createIntegrator("bdf2");b.restore(p,a.snapshot());
            test.verifyEqual(b.Derivative,-1);test.verifyEqual(b.Time,0);
            a.advance(.1);a.advance(.2);saved=a.snapshot();b.restore(p,saved);
            test.verifyEqual(b.Derivative,a.Derivative);
            test.verifyEqual(b.advance(.3),a.advance(.3),AbsTol=3e-13);
        end

        function daeRepeatedSolveAndLegacyContinuationKeepOneClock(test)
            p=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            solver=mdemat.common.dae.createIntegrator("be");
            [~,r,saved]=solver.solve(p,1,-1,[0,.3],dt=.1,maxAcceptedSteps=1);
            test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(saved.Time,solver.Time);
            [y,r]=solver.solve(p,1,-1,[0,.3],dt=.1,continuation=saved);
            test.verifyEqual(y,1/1.1^3,AbsTol=2e-12);
            test.verifyEqual(solver.Time,.3);test.verifyEqual(solver.AcceptedSteps,3);
            [y,r]=solver.solve(p,2,-2,[0,.1],dt=.1);
            test.verifyEqual(y,2/1.1,AbsTol=2e-12);test.verifyEqual(r.AcceptedSteps,1);
            test.verifyEqual(solver.AcceptedSteps,1);
        end

        function daeCustomTableauIsActuallyUsedAndUnsupportedMethodsFail(test)
            test.verifyError(@()mdemat.common.dae.createIntegrator("exrk4"),'mdemat:dae:UnsupportedMethod');
            test.verifyError(@()mdemat.common.dae.createIntegrator("imp"),'mdemat:dae:UnsupportedMethod');
            table=struct('A',1,'b',1,'c',1,'Order',1);
            solver=mdemat.common.dae.createIntegrator("dirk",tableau=table);
            p=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            y=solver.solve(p,1,-1,[0,.1],dt=.1);
            test.verifyEqual(y,1/1.1,AbsTol=2e-12);
        end

        function failedNewRunDoesNotExposeAnOldSuccessfulReport(test)
            ode=mdemat.common.ode.createIntegrator("be");p=struct('Linear',-1);
            ode.solve(p,1,[0,.1],dt=.1);accepted=ode.snapshot();
            test.verifyError(@()ode.solve(p,1,[1,0],dt=.1),'mdemat:execution:TimeInterval');
            test.verifyEqual(ode.Status,"FAILED");test.verifyEqual(ode.Report.Status,'FAILED');
            test.verifyEqual(ode.Report.Error.Identifier,'mdemat:execution:TimeInterval');
            test.verifyEqual(ode.snapshot(),accepted);test.verifyEqual(ode.Report.AcceptedTime,.1);
            ode.solve(p,2,[0,.1],dt=.1);test.verifyEqual(ode.Status,"COMPLETED");
            dae=mdemat.common.dae.createIntegrator("be");
            q=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            dae.solve(q,1,-1,[0,.1],dt=.1);accepted=dae.snapshot();
            test.verifyError(@()dae.solve(q,1,0,[0,.1],dt=.1),'mdemat:dae:InconsistentInitialData');
            test.verifyEqual(dae.Status,"FAILED");test.verifyEqual(dae.Report.Status,'FAILED');
            test.verifyEqual(dae.Report.Error.Identifier,'mdemat:dae:InconsistentInitialData');
            test.verifyEqual(dae.snapshot(),accepted);
        end

        function invalidContinuationCannotMixOldOwnerAndNewDriverTuples(test)
            ode=mdemat.common.ode.createIntegrator("be");p=struct('Linear',-1);
            [~,~,record]=ode.solve(p,1,[0,.2],dt=.1,maxAcceptedSteps=1);
            accepted=ode.snapshot();bad=record;bad.MethodState.Version=99;
            test.verifyError(@()ode.solve(p,1,[0,.2],dt=.1,continuation=bad,onFailure="return"),'mdemat:ode:InvalidContinuation');
            test.verifyEqual(ode.snapshot(),accepted);test.verifyEqual(ode.Report.Status,'FAILED');
            bad=record;bad.State=NaN;
            test.verifyError(@()ode.solve(p,1,[0,.2],dt=.1,continuation=bad,onFailure="return"),'mdemat:ode:InvalidContinuation');
            test.verifyEqual(ode.snapshot(),accepted);
            test.verifyError(@()ode.solve(p,1,[0,.2],dt=.1,onFailure="return", ...
                modelIdentity=struct('Callback',@sin)),'mdemat:ode:InvalidIdentity');
            test.verifyEqual(ode.snapshot(),accepted);test.verifyEqual(ode.Report.Error.Identifier,'mdemat:ode:InvalidIdentity');
            [~,~,zero]=mdemat.common.ode.solve(p,1,[0,0],dt=.1,method="be");zero.State=NaN;
            test.verifyError(@()ode.solve(p,1,[0,0],dt=.1,continuation=zero,onFailure="return"),'mdemat:ode:InvalidContinuation');
            test.verifyEqual(ode.snapshot(),accepted);
            dae=mdemat.common.dae.createIntegrator("be");
            q=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            [~,~,record]=dae.solve(q,1,-1,[0,.2],dt=.1,maxAcceptedSteps=1);
            accepted=dae.snapshot();bad=record;bad.MethodState.Version=99;
            test.verifyError(@()dae.solve(q,1,-1,[0,.2],dt=.1,continuation=bad,onFailure="return"),'mdemat:dae:InvalidContinuation');
            test.verifyEqual(dae.snapshot(),accepted);test.verifyEqual(dae.Report.Status,'FAILED');
            bad=record;bad.State=NaN;
            test.verifyError(@()dae.solve(q,1,-1,[0,.2],dt=.1,continuation=bad,onFailure="return"),'mdemat:dae:InvalidContinuation');
            test.verifyEqual(dae.snapshot(),accepted);
            test.verifyError(@()dae.solve(q,1,-1,[0,.2],dt=.1,onFailure="return", ...
                modelIdentity=struct('Callback',@sin)),'mdemat:dae:InvalidIdentity');
            test.verifyEqual(dae.snapshot(),accepted);
        end

        function observerFailureReturnsTheRealOwnedAcceptedPoint(test)
            ode=mdemat.common.ode.createIntegrator("be");
            [value,report,continuation]=ode.solve(struct('Linear',-1),1,[0,.2],dt=.1, ...
                observer=@fail,onFailure="return");
            test.verifyEqual(value,ode.State);test.verifyEqual(continuation.State,ode.State);
            test.verifyEqual(continuation.Time,ode.Time);test.verifyEqual(report.FinalTime,ode.Time);
            test.verifyEqual(ode.Report.Status,'FAILED');test.verifyEqual(ode.AcceptedSteps,1);
            dae=mdemat.common.dae.createIntegrator("be");
            p=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            [value,report,continuation]=dae.solve(p,1,-1,[0,.2],dt=.1, ...
                observer=@fail,onFailure="return");
            test.verifyEqual(value,dae.State);test.verifyEqual(continuation.State,dae.State);
            test.verifyEqual(continuation.Time,dae.Time);test.verifyEqual(report.FinalTime,dae.Time);
            test.verifyEqual(dae.Report.Status,'FAILED');test.verifyEqual(dae.AcceptedSteps,1);
            function fail(event,~)
                if strcmp(event.Kind,'accepted'),error('mdemat:test:TimeObjectObserver','Deliberate accepted observer failure.');end
            end
        end

        function initialResidualCannotReenterInitializeSolveOrRestore(test)
            solver=mdemat.common.dae.createIntegrator("be");
            p=struct('Residual',@(t,y,d)d+y,'Jacobian',@(t,y,d)deal(1,1));
            solver.initialize(p,1,-1,0);initial=solver.snapshot();
            solver.advance(.1);accepted=solver.snapshot();calls=0;
            guarded=struct('Residual',@residual);
            test.verifyError(@()solver.initialize(guarded,1,-1,0),'mdemat:test:InitialResidualCallback');
            test.verifyEqual(solver.snapshot(),accepted);
            test.verifyError(@()solver.solve(guarded,1,-1,[0,.1],dt=.1),'mdemat:test:InitialResidualCallback');
            test.verifyEqual(solver.snapshot(),accepted);
            test.verifyError(@()solver.restore(guarded,initial),'mdemat:test:InitialResidualCallback');
            test.verifyEqual(solver.snapshot(),accepted);test.verifyEqual(calls,3);
            test.verifyEqual(solver.Status,"FAILED");
            solver.initialize(p,1,-1,0);test.verifyEqual(solver.Status,"READY");
            function value=residual(~,~,~) %#ok<STOUT>
                calls=calls+1;test.verifyEqual(solver.snapshot(),accepted);
                test.verifyError(@()solver.reset(),'mdemat:dae:RunInProgress');
                test.verifyError(@()solver.advance(.2),'mdemat:dae:RunInProgress');
                test.verifyError(@()solver.initialize(p,1,-1,0),'mdemat:dae:RunInProgress');
                test.verifyError(@()solver.solve(p,1,-1,[0,.1],dt=.1),'mdemat:dae:RunInProgress');
                test.verifyError(@()solver.restore(p,initial),'mdemat:dae:RunInProgress');
                error('mdemat:test:InitialResidualCallback','Deliberate residual failure after rejected reentrant calls.');
            end
        end

        function convenienceFunctionsAndObjectsHaveTheSameContinuationGrammar(test)
            p=struct('Linear',-1);
            [a,ra,ca]=mdemat.common.ode.solve(p,1,[0,.2],dt=.1,method="be");
            solver=mdemat.common.ode.createIntegrator("be");
            [b,rb,cb]=solver.solve(p,1,[0,.2],dt=.1);
            test.verifyEqual(a,b);test.verifyEqual(ra.AcceptedSteps,rb.AcceptedSteps);
            test.verifyEqual(ca,cb);
        end
    end
end
