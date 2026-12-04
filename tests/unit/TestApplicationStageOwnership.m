classdef TestApplicationStageOwnership < matlab.unittest.TestCase
    methods (TestClassSetup)
        function fixtures(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(fileparts(mfilename('fullpath')),'fixtures','methods')));
        end
    end
    methods (Test)
        function injectedStructuredMethodSurvivesConfigurationFreeze(test)
            method=mdemat.common.dae.structured.BeIntegrator([0,.2]);
            scheme=mdemat.custom.execution.OdeScheme(integrator=method);
            test.verifySameHandle(scheme.TDisc,method);test.verifyEqual(scheme.Config.tFinal,.2);
        end
        function heatReportsOnlyItsAcceptedTimeAndBoundary(test)
            space=h1Space();method=EarlyStopBeProbe();
            solver=mdemat.application.parabolic.HeatSolver(space,integrator=method);
            [solution,report]=solver.solve(zeros(space.NGlobalDofs,1),.2,dt=.1, ...
                source=1,dirichletTime=@(t,X)t*ones(1,size(X,2)), ...
                dirichletTimeDerivative=@(t,X)ones(1,size(X,2)));
            constraints=mdemat.common.fem.dirichletConstraints(space, ...
                find(space.Topology.Facets.IsBoundary).',@(X)method.Time*ones(1,size(X,2)));
            test.verifyEqual(method.Time,.1);test.verifyEqual(solution.Time,method.Time);
            test.verifyEqual(report.Status,'PARTIAL');test.verifyEqual(solver.Status,"PARTIAL");
            test.verifyLessThan(norm(constraints.Matrix*solution.U-constraints.Values),2e-14);
        end
        function actualFiniteElementStageReachesHeatEvolution(test)
            space=h1Space();ordinary=mdemat.application.parabolic.HeatSolver(space);
            special=HeatSolverStageProbe(space);initial=mdemat.common.fem.interpolateField(space,@(X)sin(pi*X));
            [a,~]=ordinary.solve(initial,.01,dt=.01);
            [b,~]=special.solve(initial,.01,dt=.01);
            test.verifyGreaterThan(norm(a.U-b.U),1e-3);
            test.verifyEqual(special.StageCalls(1),1);test.verifyGreaterThan(special.StageCalls(3),0);
        end
        function stateCopyRefineAndTrustedRecordKeepActualPrivateParameters(test)
            space=h1Space();state=ParameterizedSpatialStateProbe(space,7);state.Dofs.U=ones(space.NGlobalDofs,1);
            state.History.time=.1;copied=state.copy();refined=state.refine(0);
            test.verifyClass(copied,'ParameterizedSpatialStateProbe');test.verifyClass(refined,'ParameterizedSpatialStateProbe');
            test.verifyEqual(copied.Parameter,7);test.verifyEqual(refined.Parameter,7);
            test.verifyEmpty(fieldnames(refined.Dofs));copied.Dofs.U(1)=9;test.verifyEqual(state.Dofs.U(1),1);
            fixture=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            for ext=["mat","json"]
                filename=fullfile(fixture.Folder,"typed."+ext);mdemat.utils.io.writeRecord(filename,state.snapshot());
                restored=mdemat.custom.execution.loadStudyState(filename,ParameterizedSpatialStateProbe(space,7));
                test.verifyClass(restored,'ParameterizedSpatialStateProbe');test.verifyEqual(restored.Parameter,7);test.verifyEqual(restored.Dofs,state.Dofs);
            end
        end
        function failedNumericalPhasesRestoreStateClockHistoryAndDeclaredCache(test)
            for phase=["pre","step","post"]
                scheme=RollbackSchemeProbe();scheme.FailurePhase=phase;
                state=mdemat.custom.execution.SpatialState(dgSpace());
                test.verifyError(@()mdemat.custom.execution.compute(scheme,state),'mdemat:test:Candidate');
                test.verifyEqual(state.Dofs.U,state.XDisc.fit(1));
                test.verifyEqual(scheme.Cache,0);test.verifyEqual(scheme.TDisc.Time.Now,0);
                test.verifyEqual(scheme.TDisc.Time.Count,1);test.verifyEmpty(fieldnames(state.History));
            end
        end
        function physicalRefinementKeepsRequiredEmptyStateSlots(test)
            spatial=dgSpace();velocity=mdemat.common.spm.hermiteSpace(1,3);
            owners={mdemat.application.plasma.HermiteState(spatial,velocity),mdemat.application.plasma.ApHermiteState(spatial,velocity)};
            filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'fixtures','records','state-macro-micro.mat');
            owners{end+1}=mdemat.application.radiation.MacroMicroState.load(filename);
            for k=1:numel(owners)
                original=owners{k};refined=original.refine(0);record=refined.snapshot();
                test.verifyEqual(sort(fieldnames(refined.Dofs)),sort(fieldnames(original.Dofs)));
                test.verifyTrue(all(structfun(@isempty,refined.Dofs)));
                test.verifyTrue(all(structfun(@isempty,refined.Coefs)));
                before=original.snapshot();test.verifyEqual(record.kind,before.kind);
            end
        end
        function legacySchemeConstructorsKeepTheInjectedActualTimeMethod(test)
            constructors={@mdemat.application.hyperbolic.UwdgScheme,@mdemat.application.hyperbolic.SldgScheme,@mdemat.application.parabolic.LdgScheme};
            config=struct('tFinal',.2,'dt',.1,'ic',1,'cfl',[]);
            for k=1:3
                method=mdemat.common.dae.structured.BeIntegrator([0,.2]);patch=config;
                if k<3,patch.advection=1;else,patch.diffusion=1;end
                scheme=constructors{k}(config=patch,integrator=method);
                test.verifySameHandle(scheme.TDisc,method);
                state=mdemat.custom.execution.SpatialState(dgSpace());
                result=mdemat.custom.execution.compute(scheme,state,maxSteps=1);
                test.verifyEqual(scheme.TDisc.Time.Now,.1);test.verifyFalse(result.execution.completed);
                test.verifyEqual(state.Dofs.U,state.XDisc.fit(1),AbsTol=3e-13);
            end
        end
        function stateRuntimeWorkspaceBelongsToTheActualOwner(test)
            state=ParameterizedSpatialStateProbe(h1Space(),7);state.Dofs.U=1;before=state.captureWorkspace();
            state.Dofs.U=2;state.restoreWorkspace(before);test.verifyEqual(state.Dofs.U,1);
            another=state.copy();test.verifyError(@()another.restoreWorkspace(before),'mdemat:state:RuntimeWorkspace');
        end
        function runtimeRollbackAcceptsClockOnlyWorkspacesWithoutWeakeningFiles(test)
            integrators={mdemat.common.dae.structured.BeIntegrator([0,.3]), ...
                mdemat.common.splitting.StrangIntegrator(factors={ ...
                mdemat.common.dae.structured.BeIntegrator([0,.3]), ...
                mdemat.common.dae.structured.BeIntegrator([0,.3])})};
            for k=1:numel(integrators)
                method=integrators{k};method.setTimeStep(dt=.1);method.advance();
                before=method.Time;workspace=method.captureWorkspace();
                test.verifyError(@()method.snapshot(),'mdemat:ode:InvalidCheckpoint');
                method.setTimeStep(dt=.1);method.advance();method.restoreWorkspace(workspace);
                test.verifyEqual(method.Time,before);
                if isa(method,'mdemat.common.splitting.SeparableIntegrator')
                    test.verifyEqual(method.Factors{1}.Time,before);test.verifyEqual(method.Factors{2}.Time,before);
                end
            end
        end
        function crossSpaceImportNeverDowngradesAnUnknownDerivedElement(test)
            originalSpace=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2),ReferenceExpansionProbe(1,1));
            original=ParameterizedSpatialStateProbe(originalSpace,7);original.Dofs.U=originalSpace.fit(1);
            record=original.snapshot();restored=original.copy();restored.restoreSnapshot(record,restoreSpaces=true);
            test.verifyClass(restored.XDisc.Element,'ReferenceExpansionProbe');
            test.verifySameHandle(restored.XDisc.Element,originalSpace.Element);
            otherSpace=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],4),ReferenceExpansionProbe(1,1));
            other=ParameterizedSpatialStateProbe(otherSpace,7);other.Dofs.U=otherSpace.fit(2);before=other.Dofs;
            test.verifyError(@()other.restoreSnapshot(record,restoreSpaces=true),'mdemat:persistence:PrototypeMismatch');
            test.verifyEqual(other.Dofs,before);test.verifySameHandle(other.XDisc,otherSpace);
        end
        function nestedKineticDecoderPassesTheTrustedActualSpectralPrototype(test)
            ordinary=mdemat.common.spm.hermiteSpace(1,3);
            actual=RepresentationSpectralSpace(ordinary.Basis,ordinary.Domain,ordinary.Measure,ordinary.Projection, ...
                mass=ordinary.Mass,design=ordinary.Design,representation=ordinary.RepresentationType,reduction=ordinary.DimReduction);
            owner=mdemat.custom.kinetic.WeightedSumSpace([],actual);
            descriptor=mdemat.custom.execution.State.describeRepresentation(owner);
            restored=mdemat.custom.execution.State.restoreRepresentation(descriptor,prototype=owner);
            test.verifyClass(restored.Rhs,'RepresentationSpectralSpace');
            test.verifyEqual(mdemat.custom.execution.State.describeRepresentation(restored),descriptor);
        end
        function lowRankTransportRetainsActualTimeMethodAndStages(test)
            nx=4;weights=[.5;.5];velocities=[-1,1];
            initial=mdemat.data.lowrank.MatrixFactors(ones(nx,1),1,ones(2,1), ...
                Axes=["x","v"],LeftMetric=speye(nx)/nx,RightMetric=diag(weights));
            actual=KslMethodProbe();solver=mdemat.application.radiation.LowRankTransportSolver(integrator=actual);
            [value,report]=solver.solve(initial,velocities,weights,[0,.01],.01);
            test.verifySameHandle(solver.Integrator,actual);test.verifyEqual(actual.SCalls,1);
            test.verifyEqual(value.Field.materialize(),initial.materialize(),AbsTol=2e-13);
            test.verifyEqual(report.TimeMethod,'KslMethodProbe');
        end
        function macroMicroScratchPreservesActualStateAndOwnsWeights(test)
            filename=fullfile(fileparts(fileparts(mfilename('fullpath'))),'fixtures','records','state-macro-micro.mat');
            base=mdemat.application.radiation.MacroMicroState.load(filename);
            state=MacroStateProbe(base.XDisc,base.VDisc);state.Dofs=base.Dofs;state.Coefs=base.Coefs;
            state.History=base.History;state.Levels=base.Levels;state.Decomposition=base.Decomposition;
            scratch=state.stageWorkspace();copied=state.copy();fresh=state.refine(0);
            test.verifyClass(scratch,'MacroStateProbe');test.verifyClass(copied,'MacroStateProbe');test.verifyClass(fresh,'MacroStateProbe');
            test.verifyEqual(scratch.Parameter,7);test.verifyEqual(scratch.Coefs,state.Coefs);
            test.verifyEmpty(fieldnames(scratch.Dofs));test.verifyEmpty(fieldnames(scratch.History));
            weights=state.VDisc.LhsWeight;
            scratch.VDisc.setLhsWeight(2*ones(state.NVMacroDofs,1));
            test.verifyEqual(state.VDisc.LhsWeight,weights);
            test.verifyNotSameHandle(scratch.VDisc,state.VDisc);
        end
        function penaltySpecializationIsSharedByRecipeAndCompiledDg(test)
            mesh=mdemat.data.mesh.Grid.uniform([0,1],3);
            for recipe=[false,true]
                if recipe,element=mdemat.common.fem.modalElement("interval",1);
                else,element=mdemat.common.fem.orthotopeExpansion(1,1);end
                space=mdemat.common.fem.Space(mesh,element);
                standard=mdemat.custom.dg.AdjointAssembly(space,'periodic',{'all','right';'left',''});
                actual=PenaltyAssemblyProbe(space,'periodic',{'all','right';'left',''});
                a=standard.assemblePair(1);b=actual.assemblePair(1);
                test.verifyEqual(b{1,1}{1},2*a{1,1}{1},AbsTol=2e-12);
                test.verifyGreaterThan(actual.PenaltyCalls,0);
            end
        end
        function characteristicQuadratureUsesTheActualReferenceElementStage(test)
            element=ReferenceExpansionProbe(1,1);
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3),element);
            assembly=mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
            original=element.Volume.Nodes;element.Queries={};
            assembly.assembleMatrix(1,0,.07);
            changed=false;
            for k=1:numel(element.Queries)
                nodes=element.Queries{k};distance=min(abs(nodes(:)-original(:).'),[],2);
                changed=changed||any(distance>1e-10);
            end
            test.verifyTrue(changed,'Clipped nodes must reach the actual Element reference stage.');
        end
        function failedCharacteristicCandidateRestoresAcceptedClippingCache(test)
            space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],3), ...
                mdemat.common.fem.orthotopeExpansion(1,1));
            actual=ClippingAssemblyProbe(space,'periodic');actual.assembleMatrix(1,0,.01);
            pieces=actual.VolumePieces;status=actual.Status;actual.Reject=true;
            test.verifyError(@()actual.assembleMatrix(1,0,.02),'mdemat:test:ClippingFailure');
            test.verifyEqual(actual.VolumePieces,pieces);test.verifyEqual(actual.Status,status);
            actual.Reject=false;test.verifyNotEmpty(actual.assembleMatrix(1,0,.02));
        end
        function plasmaExecutesTheActualRootCompositionStage(test)
            x=dgSpace();v=mdemat.common.spm.hermiteSpace(1,4);
            config=struct('tFinal',.02,'dt',.02,'cfl',[],'nh',4,'epsilon',.4,'useFilter',false);
            config.ic=@(X,n)[1+.03*cos(2*pi*X(1,:));zeros(n-1,size(X,2))];
            base=mdemat.application.plasma.DghsScheme(config=config);
            factors={mdemat.common.dae.structured.BeIntegrator(.02),mdemat.common.dae.structured.BeIntegrator(.02)};
            composition=ReversedStrangProbe(factors=factors);
            actual=mdemat.application.plasma.DghsScheme(config=config,integrator=composition);
            a=mdemat.application.plasma.HermiteState(x,v);b=mdemat.application.plasma.HermiteState(x,v);
            base.initialize(a);actual.initialize(b);
            base.preStep(a);base.step(a);base.postStep(a);
            actual.preStep(b);actual.step(b);actual.postStep(b);
            test.verifyEqual(composition.ScheduleCalls,1);test.verifyEqual(actual.TDisc.Time.Now,.02);
            test.verifyGreaterThan(norm(a.Dofs.D-b.Dofs.D,'fro'),1e-12);
        end
        function numericalCallbackCannotReplaceItsActiveTemporalOwner(test)
            scheme=RollbackSchemeProbe();scheme.FailurePhase="replace";method=scheme.TDisc;
            state=mdemat.custom.execution.SpatialState(dgSpace());
            test.verifyError(@()mdemat.custom.execution.compute(scheme,state),'mdemat:execution:ReentrantMutation');
            test.verifySameHandle(scheme.TDisc,method);test.verifyEqual(method.Time.Now,0);
            test.verifyEqual(state.Dofs.U,state.XDisc.fit(1));test.verifyEqual(scheme.Cache,0);
        end
        function acceptedObserverFailureDoesNotUndoAcceptedNumerics(test)
            scheme=RollbackSchemeProbe();state=mdemat.custom.execution.SpatialState(dgSpace());
            test.verifyError(@()mdemat.custom.execution.compute(scheme,state,callback=@rejectAccepted),'mdemat:test:Observer');
            test.verifyEqual(scheme.TDisc.Time.Now,.1);test.verifyEqual(scheme.TDisc.Time.Count,2);test.verifyEqual(scheme.Cache,1);
        end
    end
end
function space=h1Space()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2),mdemat.common.fem.lagrangeElement('interval',1));
end
function space=dgSpace()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2),mdemat.common.fem.orthotopeExpansion(1,1));
end
function rejectAccepted(event,~)
if strcmp(event.phase,'accepted'),error('mdemat:test:Observer','Accepted observer failure.');end
end
