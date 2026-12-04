classdef TestProcessTimeKernels < matlab.unittest.TestCase
    % Independent mathematical contracts for ordinary and constrained time.
    methods (Test)
        function everyOrdinaryMethodRetainsItsLinearOrder(test)
            catalog=mdemat.common.ode.methodCatalog();
            for j=1:numel(catalog)
                errors=zeros(1,3);
                for level=1:3
                    count=8*2^(level-1);y=1;work=[];
                    p=struct('Linear',-1,'Method',catalog(j).Name);
                    for k=1:count
                        [y,work]=mdemat.common.ode.step(p,y,[(k-1)/count,k/count],work);
                    end
                    errors(level)=abs(y-exp(-1));
                end
                test.verifyGreaterThan(log2(errors(2)/errors(3)),catalog(j).Order-0.4,char(catalog(j).Name));
            end
        end
        function nativeFieldsShareTheirLeadingAxisMass(test)
            initial=reshape(1:12,3,2,2);p=struct('Mass',2*speye(3),'Linear',-speye(3),'Method',"be");
            [y,work]=mdemat.common.ode.step(p,initial,[0,0.2],[]);
            test.verifyEqual(y,initial/1.1,AbsTol=2e-14);
            test.verifySize(work.Cache{2}.A,[3,3]);
            saved=mdemat.common.ode.captureMethod(work);test.verifyEmpty(saved.Cache);
            [a,~]=mdemat.common.ode.step(p,y,[0.2,0.4],work);
            [b,~]=mdemat.common.ode.step(p,y,[0.2,0.4],saved);
            test.verifyEqual(a,b,AbsTol=2e-14);
        end
        function nonlinearFieldsAreOnlyFlattenedAtNewtonBoundary(test)
            initial=[1,2;3,4];p=struct('Mass',speye(2),'Rhs',@(t,y)-y.^2,'Method',"be");
            [y,~]=mdemat.common.ode.step(p,initial,[0,0.1],[]);
            expected=(sqrt(1+0.4*initial)-1)/0.2;
            test.verifyEqual(y,expected,AbsTol=5e-10);
        end
        function everyOrdinaryMethodRejectsSingularMass(test)
            catalog=mdemat.common.ode.methodCatalog();
            for k=1:numel(catalog)
                p=struct('Mass',0,'Linear',-1,'Method',catalog(k).Name);
                test.verifyError(@()mdemat.common.ode.step(p,1,[0,0.1],[]),'mdemat:ode:SingularMass');
            end
            % Small pivots are units, not evidence of rank deficiency.
            p=struct('Mass',diag([1e-240,1e240]),'Linear',zeros(2),'Method',"bdf2");
            y=mdemat.common.ode.step(p,[1e240;1e-240],[0,0.1],[]);
            test.verifyEqual(y,[1e240;1e-240],RelTol=2e-14);
        end
        function ordinaryMassAndConservedProductAreDifferentProblems(test)
            p=struct('Mass',@(t)1+t,'Method',"exrk4");
            [u,~]=mdemat.common.ode.step(p,1,[0,0.2],[]);test.verifyEqual(u,1,AbsTol=2e-14);
            [ordinary,q,readout]=mdemat.common.ode.conservedProblem(p,1,0);
            [q,~]=mdemat.common.ode.step(ordinary,q,[0,0.2],[]);
            test.verifyEqual(readout(0.2,q),1/1.2,AbsTol=2e-14);
        end
        function imexInitialSlopeUsesItsOwnMassEpoch(test)
            p=struct('Mass',@(t)1+t,'Explicit',@(t,u)1+t,'Method',"ars111");
            [y,~]=mdemat.common.ode.step(p,0,[0,0.2],[]);
            test.verifyEqual(y,0.2,AbsTol=2e-14);
        end
        function stageAcceptanceHasNoBareMassUnitFloor(test)
            for scale=[1e-120,1,1e120]
                p=struct('Mass',scale*1e100,'Linear',-scale*1e100,'Method',"be", ...
                    'SolveStage',@(t,a,b,guess)guess);
                test.verifyError(@()mdemat.common.ode.step(p,1e-100,[0,0.1],[]),'mdemat:ode:NonlinearStageFailed');
            end
        end
        function residualDaeEnforcesItsNonlinearAlgebraicEquation(test)
            p=struct('Residual',@(t,y,d)[d(1)+y(1);y(2)-y(1)^2], ...
                'ResidualScale',[1;1],'Method',"bdf3", ...
                'DifferentialVariables',[true;false],'DifferentialEquations',[true;false]);
            y=[1;1];w=[];
            for k=1:20,[y,w,info]=mdemat.common.dae.step(p,y,[(k-1)/20,k/20],w);end
            test.verifyLessThan(norm(y-[exp(-1);exp(-2)]),2e-4);
            test.verifyLessThan(abs(y(2)-y(1)^2),1e-10);
            test.verifyLessThan(info.InnerReport.StageReports{end}.AlgebraicResidualNorm,1e-10);
        end
        function explicitMasksControlInitialConsistency(test)
            p=struct('Residual',@(t,y,d)[d(1)+y(1);y(2)-y(1)^2],'ResidualScale',[1;1]);
            [y,d,r]=mdemat.common.dae.consistentInitial(p,0,[1;4],[0;0], ...
                fixedState=[true;false],fixedDerivative=[false;true]);
            test.verifyEqual(y,[1;1],AbsTol=1e-10);test.verifyEqual(d,[-1;0],AbsTol=1e-10);test.verifyTrue(r.Converged);
        end
        function ordinaryAndResidualSolvesUseTheSharedDriver(test)
            [y,r,c]=mdemat.common.ode.solve(struct('Linear',-1),1,[0,1],dt=0.1,method="exrk4",maxAcceptedSteps=4,history=true);
            test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(r.FinalTime,0.4,AbsTol=1e-15);
            [z,done]=mdemat.common.ode.solve(struct('Linear',-1),1,[0,1],dt=0.1,method="exrk4",continuation=c);
            test.verifyEqual(done.Status,'COMPLETED');test.verifyLessThan(abs(z-exp(-1)),5e-7);test.verifyLessThan(y,1);
            p=struct('Residual',@(t,u,d)d+u,'ResidualScale',1);
            [z,done]=mdemat.common.dae.solve(p,1,-1,[0,0.1],dt=0.1,method="be");
            test.verifyEqual(done.Status,'COMPLETED');test.verifyEqual(z,1/1.1,AbsTol=1e-10);
        end
        function fullSaddlePointMayHaveSingularAlgebraicBlock(test)
            p=struct('Mass',1,'Linear',0,'Coupling',1,'Source',1, ...
                'ConstraintLeft',1,'ConstraintRight',0,'ConstraintValue',0,'ResidualScale',[1;1]);
            [y,r]=mdemat.common.dae.solveConstrained(p,[0;-1],[0;0],[0,0.2],dt=0.1,method="bdf3");
            test.verifyEqual(y,[0;-1],AbsTol=1e-11);test.verifyEqual(r.Status,'COMPLETED');
        end
        function invalidDaeScalesAreRejectedBeforeInitialization(test)
            for scale={0,-1,NaN,Inf,[1;2]}
                p=struct('Residual',@(t,y,d)d+y,'ResidualScale',scale{1});
                test.verifyError(@()mdemat.common.dae.solve(p,0,0,[0,1],dt=0.1),'mdemat:dae:InvalidResidualScale');
                test.verifyError(@()mdemat.common.dae.step(p,0,[0,0.1],[]),'mdemat:dae:InvalidResidualScale');
                test.verifyError(@()mdemat.common.dae.consistentInitial(p,0,0,0,fixedState=true,fixedDerivative=false),'mdemat:dae:InvalidResidualScale');
            end
        end
        function transferRequiresItsExplicitOwnerDeclaration(test)
            method=mdemat.common.dae.structured.BeIntegrator(1);method.setTimeStep(dt=0.1);method.update(1);
            test.verifyError(@()method.step(M=@pair),'mdemat:dae:AmbiguousTwoTimeMass');
            actual=method.step(M=mdemat.custom.sldg.transferEquation(@pair));
            test.verifyEqual(actual,exp(0.1),AbsTol=2e-14);
        end
    end
end
function [lift,T]=pair(to,from)
lift=0;T=exp(to-from);
end
