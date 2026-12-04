classdef TestPotentialDiffusionSolver < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(fileparts(mfilename('fullpath')),'fixtures')));
        end
    end
    methods (Test)
        function sourceIsIntegratedOnceAndAcceptedAuxiliaryDoesNotRepeatIt(test)
            space=makeSpace();assembly=DoCFluxProbe(space);
            solver=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space,assembly=assembly);
            calls=0;problem=zeroLaw(.7,@source);
            [u,r]=solver.solve(problem,[0,.01],dt=.001,history=true);
            test.verifyEqual(u.U,.72*ones(space.NGlobalDofs,1),AbsTol=8e-13);
            test.verifyEqual(r.MassChange,.02,AbsTol=8e-13);
            test.verifyEqual(u.AuxiliaryCoefficients,zeros(size(u.U)));
            test.verifyEqual(calls,space.NMeshElements*(assembly.AuxiliaryRecoveries-1));
            test.verifyEqual(numel(r.History.Time),r.AcceptedSteps+1);
            test.verifyEqual(u.Time,solver.Time);test.verifyEqual(solver.Integrator.State,u.U);
            function f=source(X,~,~),calls=calls+1;f=2+zeros(size(X));end
        end
        function partialRunContinuationOwnsOnlyAcceptedTimeAndQ(test)
            space=makeSpace();solver=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space);
            p=zeroLaw(.7,2);identity=struct('Model','linear-in-time source');
            [partial,r,c]=solver.solve(p,[0,.01],dt=.001,maxAcceptedSteps=1,modelIdentity=identity);
            test.verifyEqual(r.Status,'PARTIAL');test.verifyEqual(partial.Time,.001,AbsTol=2e-17);
            test.verifyEqual(partial.U,.702*ones(space.NGlobalDofs,1),AbsTol=5e-13);
            [final,r]=solver.solve(p,[0,.01],dt=.001,continuation=c,modelIdentity=identity);
            test.verifyEqual(final.Time,.01);test.verifyEqual(final.U,.72*ones(space.NGlobalDofs,1),AbsTol=8e-13);
            test.verifyEqual(r.InitialMass,.702,AbsTol=5e-13);test.verifyEqual(r.MassChange,.018,AbsTol=8e-13);
        end
        function conservativeConvectionComposesWithoutDuplicatingSource(test)
            space=makeSpace();convection=mdemat.application.hyperbolic.conservationLawProblem( ...
                @(X,t,u)zeros(1,1,size(X,2))+0*t+reshape(0*u,1,1,[]), ...
                @(X,t,ul,ur,n)zeros(1,size(X,2))+0*t+0*ul+0*ur+0*n,.7);
            p=mdemat.application.parabolic.potentialDiffusionProblem(@(u)zeros(size(u)), ...
                @(u)zeros(size(u)),.7,diffusivityBound=0,source=2,convection=convection);
            solver=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space);
            [u,r]=solver.solve(p,[0,.002],dt=.001);
            test.verifyTrue(r.ConvectionIncluded);test.verifyTrue(r.SourceIncludedOnce);
            test.verifyEqual(u.U,.704*ones(space.NGlobalDofs,1),AbsTol=6e-13);
            convection.Source=1;
            test.verifyError(@()mdemat.application.parabolic.potentialDiffusionProblem( ...
                @(u)u,@(u)ones(size(u)),.7,diffusivityBound=1,convection=convection), ...
                'mdemat:potentialDiffusion:Convection');
        end
        function appStagesAndRepeatedRunsRemainExplicit(test)
            space=makeSpace();method=DoCSolverProbe(space);method.InitialScale=2;p=zeroLaw(.5,0);
            [u,~]=method.solve(p,[0,.001],dt=.001);
            test.verifyEqual(method.InitialCalls,1);test.verifyEqual(u.U,ones(space.NGlobalDofs,1),AbsTol=4e-13);
            bad=p;bad.BoundaryType="dirichlet";
            test.verifyError(@()method.solve(bad,[0,.001],dt=.001),'mdemat:potentialDiffusion:Problem');
            test.verifyEqual(method.Status,"FAILED");test.verifyEmpty(fieldnames(method.Solution));
            method.InitialScale=1;u=method.solve(p,[0,.001],dt=.001);
            test.verifyEqual(u.U,.5*ones(space.NGlobalDofs,1),AbsTol=4e-13);
            method.reset();test.verifyEmpty(method.Integrator.State);test.verifyFalse(method.Assembly.Prepared);
        end
        function continuationBindsPortableSpaceAndActualSpatialMathematics(test)
            space=makeSpace();p=zeroLaw(.7,2);user=struct('Model','zero diffusion with source two');
            method=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space);
            [~,~,record]=method.solve(p,[0,.01],dt=.001,maxAcceptedSteps=1,modelIdentity=user);
            % An equivalent independently constructed space can resume; a
            % same-sized but different geometry cannot reinterpret its DOFs.
            equivalent=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(makeSpace());
            u=equivalent.solve(p,[0,.01],dt=.001,continuation=record,modelIdentity=user);
            test.verifyEqual(u.U,.72*ones(space.NGlobalDofs,1),AbsTol=8e-13);
            otherSpace=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.1,.4,.8,1]}), ...
                mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
            changed=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(otherSpace);
            test.verifyError(@()changed.solve(p,[0,.01],dt=.001,continuation=record,modelIdentity=user), ...
                'mdemat:execution:InvalidContinuation');
            changed=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space,penaltyFactor=5);
            test.verifyError(@()changed.solve(p,[0,.01],dt=.001,continuation=record,modelIdentity=user), ...
                'mdemat:execution:InvalidContinuation');
            actual=DoCFluxProbe(space);variant=mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space,assembly=actual);
            [~,~,record]=variant.solve(p,[0,.01],dt=.001,maxAcceptedSteps=1,modelIdentity=user);actual.Scale=.5;
            test.verifyError(@()variant.solve(p,[0,.01],dt=.001,continuation=record,modelIdentity=user), ...
                'mdemat:execution:InvalidContinuation');
            test.verifyError(@()variant.solve(p,[0,.01],dt=.001,continuation=record), ...
                'mdemat:potentialDiffusion:ModelIdentity');
        end
    end
end
function space=makeSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid({[0,.2,.45,.7,1]}), ...
    mdemat.common.fem.lagrangeElement("interval",1,conformity="L2"));
end
function p=zeroLaw(initial,source)
p=mdemat.application.parabolic.potentialDiffusionProblem(@(u)zeros(size(u)), ...
    @(u)zeros(size(u)),initial,diffusivityBound=0,source=source);
end
