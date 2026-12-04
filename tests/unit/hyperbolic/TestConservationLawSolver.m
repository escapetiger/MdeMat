classdef TestConservationLawSolver < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixturePath(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
        end
    end
    methods (Test)
        function retainedIntegratorDoesNotKeepItsCompletedOwnerAlive(test)
            released=containers.Map({'Released'},{false});
            integrator=completedIntegrator(lineSpace(),released);
            test.verifyTrue(released('Released'));
            test.verifyEqual(integrator.Time,.005);
            test.verifyEqual(integrator.AcceptedSteps,1);
        end

        function integerPhysicalInputsUseFloatingNumericalArithmetic(test)
            s=lineSpace();
            for callback=[false,true]
                if callback
                    initial=@(X)repmat(int16([1;2]),1,size(X,2));
                    source=@(X,t,U)repmat(int16([3;-2]),1,size(X,2));
                else,initial=int16([1;2]);source=int16([3;-2]);end
                p=mdemat.application.hyperbolic.conservationLawProblem( ...
                    @(X,t,U)zeros(2,1,size(X,2),'int8'), ...
                    @(X,t,L,R,n)zeros(1,size(X,2),'uint8'),initial,components=2,source=source, ...
                    boundaryType="exterior",boundaryState=@(X,t,U,n)ones(2,size(X,2),'uint8'));
                owner=mdemat.application.hyperbolic.ConservationLawSolver(s);
                [value,report]=owner.solve(p,[0,.01],dt=.005);
                test.verifyClass(value.U,'double');
                test.verifyEqual(value.U,s.fit([1.03,1.98]),AbsTol=5e-13);
                test.verifyEqual(report.MassChange,[.03,-.02],AbsTol=5e-13);
            end
        end

        function changedOwnerMathematicsCannotCommitATrialOrPublishASolution(test)
            s=lineSpace();owner=ConservationSolverProbe(s);p=linearProblem();p.Source=@changeOwner;
            test.verifyError(@()owner.solve(p,[0,.01],dt=.005),'mdemat:conservation:ConfigurationChanged');
            test.verifyEqual(owner.Time,0);test.verifyEqual(owner.Integrator.AcceptedSteps,0);
            test.verifyEmpty(fieldnames(owner.Solution));test.verifyEqual(owner.Status,"FAILED");
            flux=CountingRusanovFlux();owner=mdemat.application.hyperbolic.ConservationLawSolver(s,numericalFlux=flux);
            p=linearProblem();
            test.verifyError(@()owner.solve(p,[0,.005],dt=.005,observer=@changeObserver), ...
                'mdemat:conservation:ConfigurationChanged');
            test.verifyEqual(owner.Time,.005);test.verifyEqual(owner.Integrator.AcceptedSteps,1);
            test.verifyEmpty(fieldnames(owner.Solution));test.verifyEqual(owner.Status,"FAILED");
            function value=changeOwner(~,~,U)
                owner.Variant=owner.Variant+1;value=zeros(size(U));
            end
            function changeObserver(event,~)
                if strcmp(event.Kind,'accepted'),flux.Viscosity=2;end
            end
        end

        function numericAndCallbackInitialSystemsUseIndependentScalarFields(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            elements={mdemat.common.fem.modalElement("interval",1),mdemat.common.fem.orthotopeExpansion(1,1)};
            for k=1:2
                s=mdemat.common.fem.Space(mesh,elements{k});
                for initial={[1;2],@(X)[1+0*X;2+0*X]}
                    p=mdemat.application.hyperbolic.conservationLawProblem( ...
                        @(X,t,U)reshape([1,.2;.2,-1]*U,2,1,[]), ...
                        @(X,t,L,R,n)repmat(sqrt(1.04),1,size(X,2)),initial{1},components=2);
                    owner=mdemat.application.hyperbolic.ConservationLawSolver(s);
                    value=owner.solve(p,[0,.01],dt=.01);
                    test.verifySize(value.U,[s.NGlobalDofs,2]);
                    test.verifyEqual(value.U,s.fit([1,2]),AbsTol=3e-13);
                end
            end
        end
        function concreteFluxAndAssemblyStagesExecuteOnCanonicalFaces(test)
            s=lineSpace();flux=CountingRusanovFlux();
            assembly=CountingConservationAssembly(s,flux);
            p=linearProblem();C=s.fit(@(x)sin(2*pi*x));
            [~,a]=assembly.residual(C,0,p);
            test.verifyEqual(assembly.CellPreparations,s.NMeshElements);
            test.verifyEqual(assembly.VolumeCalls,s.NMeshElements);
            test.verifyEqual(assembly.MassCalls,s.NMeshElements);
            test.verifyEqual(assembly.FacetCalls,a.CanonicalFacets);
            test.verifyEqual(flux.DissipationCalls,a.CanonicalFacets);
            assembly.residual(C,.1,p);
            test.verifyEqual(assembly.CellPreparations,s.NMeshElements);
            test.verifyEqual(assembly.FacetCalls,2*a.CanonicalFacets);
        end

        function fixedAndOwnerSchedulesUseTheActualAcceptedIntegrator(test)
            s=lineSpace();p=linearProblem();owner=ConservationSolverProbe(s);
            [solution,report]=owner.solve(p,[0,.1],dt=.025,history=true);
            test.verifyEqual(owner.Time,.1);test.verifyEqual(owner.Integrator.State,solution.U);
            test.verifyEqual(report.Time.AcceptedSteps,4);test.verifyEqual(owner.Proposals,0);
            test.verifyEqual(report.Time.History.State{end},solution.U);
            test.verifyEqual(report.Time.History.Time(end),solution.Time);
            test.verifyEqual(owner.InitialCalls,1);test.verifyEqual(owner.AssemblyCalls,1);
            [again,second]=owner.solve(p,[0,.1],dt=.025);
            test.verifyEqual(again.U,solution.U);test.verifyEqual(second.Time.AcceptedSteps,4);
            test.verifyEqual(owner.Integrator.AcceptedSteps,4);
            test.verifyEqual(report.MassChange,0,AbsTol=2e-13);
        end

        function nonlinearCflIsRecomputedAtEveryAcceptedStateAndResumes(test)
            s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),mdemat.common.fem.modalElement("interval",0));
            p=mdemat.application.hyperbolic.conservationLawProblem( ...
                @(X,t,U)reshape((1+3*t)*U,1,1,[]), ...
                @(X,t,L,R,n)repmat(1+3*t,1,size(X,2)),1);
            owner=ConservationSolverProbe(s);identity=struct('Model','time-dependent-speed');
            [part,report,continuation]=owner.solve(p,[0,.2],dt=1,cfl=.5, ...
                maxAcceptedSteps=2,history=true,modelIdentity=identity);
            steps=diff(report.Time.History.Time);
            test.verifyEqual(steps(1),.0625,AbsTol=3e-15);
            test.verifyLessThan(steps(2),steps(1));
            test.verifyEqual(owner.Proposals,2);test.verifyEqual(report.CflProposals,2);
            test.verifyEqual(owner.Status,"PARTIAL");test.verifyEqual(part.Time,report.Time.FinalTime);
            [resumed,last]=owner.solve(p,[0,.2],dt=1,cfl=.5,continuation=continuation,modelIdentity=identity);
            test.verifyEqual(owner.Status,"COMPLETED");test.verifyEqual(resumed.Time,.2);
            test.verifyTrue(last.Time.Resumed);
            test.verifyEqual(resumed.U,s.fit(1),AbsTol=3e-14);
            test.verifyError(@()owner.solve(p,[0,.2],dt=1,cfl=.5,continuation=continuation, ...
                modelIdentity=struct('Model','different')),'mdemat:execution:InvalidContinuation');
        end

        function failedModelsAndReentrantCallbacksDoNotPublishBadSolutions(test)
            s=lineSpace();owner=mdemat.application.hyperbolic.ConservationLawSolver(s);p=linearProblem();
            wrong=p;wrong.Flux=@(X,t,U)NaN(size(U));
            test.verifyError(@()owner.solve(wrong,[0,.01],dt=.01),'mdemat:dg:ConservationFlux');
            test.verifyEqual(owner.Status,"FAILED");test.verifyEmpty(fieldnames(owner.Solution));
            wrong=p;wrong.Source=@reenter;
            test.verifyError(@()owner.solve(wrong,[0,.01],dt=.01),'mdemat:conservation:Running');
            test.verifyEmpty(fieldnames(owner.Solution));
            [value,report]=owner.solve(p,[0,.01],dt=.01);
            test.verifyEqual(owner.Status,"COMPLETED");test.verifyEqual(value.U,owner.Integrator.State);
            test.verifyEqual(report.Time.AcceptedSteps,1);
            function value=reenter(varargin)
                owner.solve(p,[0,.01],dt=.01);value=0;
            end
        end

        function explicitModelIdentityIsRequiredForPersistence(test)
            s=lineSpace();owner=mdemat.application.hyperbolic.ConservationLawSolver(s);p=linearProblem();
            test.verifyError(@()owner.solve(p,[0,.01],dt=.01,checkpoint=@(record)[]), ...
                'mdemat:conservation:ModelIdentity');
            test.verifyError(@()mdemat.application.hyperbolic.conservationLawProblem( ...
                p.Flux,p.WaveSpeed,[1;2]),'mdemat:conservation:Initial');
            test.verifyError(@()mdemat.application.hyperbolic.conservationLawProblem( ...
                p.Flux,p.WaveSpeed,1,boundaryType="exterior"),'mdemat:conservation:Boundary');
            [solution,report]=mdemat.application.hyperbolic.solveConservationLaw(p,s,[0,0],dt=.1);
            test.verifyEqual(solution.Time,0);test.verifyEqual(report.Time.AcceptedSteps,0);
        end
    end
end
function s=lineSpace()
s=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),mdemat.common.fem.modalElement("interval",1));
end
function p=linearProblem()
p=mdemat.application.hyperbolic.conservationLawProblem( ...
    @(X,t,U)reshape(U,1,1,[]),@(X,t,L,R,n)ones(1,size(X,2)),@(X)sin(2*pi*X));
end

function integrator=completedIntegrator(space,released)
owner=ConservationSolverProbe(space);
owner.ReleaseProbe=onCleanup(@()markReleased(released));
owner.solve(linearProblem(),[0,.005],dt=.005);
integrator=owner.Integrator;
end
function markReleased(released)
released('Released')=true;
end
