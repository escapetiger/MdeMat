classdef TestRadiationBlockActionContracts < matlab.unittest.TestCase
    % Compiled radiation block action, time partitions and cold checkpoint rebuild.
    methods (Test)
        function forcedActionMatchesCompiledPhysicsInEveryLayout(test)
            for layout={'mixed','macro','micro'}
                [config,prototype]=model(layout{1},0.02);
                assembled=mdemat.application.radiation.MmDgScheme(config=config);
                reference=assembled.initialize(prototype.copy());
                config.linearAssemblyMaxBytes=1;
                blocked=mdemat.application.radiation.MmDgScheme(config=config);
                state=blocked.initialize(prototype.copy());
                test.verifyEmpty(blocked.L);test.verifyClass(blocked.F,'function_handle');
                vector=sin((1:numel(pack(state))).')+1i*cos(sqrt(2)*(1:numel(pack(state))).');
                before=state.snapshot();cache=state.Cache;status=state.Status;
                actual=blocked.F(vector,0.013);expected=assembled.L*vector;
                test.verifyLessThan(norm(actual-expected)/max(1,norm(expected)),3e-14);
                test.verifyEqual(state.snapshot(),before);
                test.verifyEqual(state.Cache,cache);test.verifyEqual(state.Status,status);
                test.verifyEqual(pack(state),pack(reference));
            end
        end

        function actualStepsPreserveTheSelectedUnsplitMethods(test)
            for method={'fe','ssprk3','be','sdirk3','bdf2','bdf3'}
                [config,prototype]=model('mixed',0.02);config.tOdeIntName=method{1};
                assembled=mdemat.application.radiation.MmDgScheme(config=config);
                reference=assembled.initialize(prototype.copy());
                config.linearAssemblyMaxBytes=1;
                blocked=mdemat.application.radiation.MmDgScheme(config=config);
                actual=blocked.initialize(prototype.copy());
                blocked.TDisc.NonlinearTolerance=1e-13;assembled.TDisc.NonlinearTolerance=1e-13;
                for step=1:4
                    reference=advance(assembled,reference);actual=advance(blocked,actual);
                    test.verifyLessThan(norm(pack(actual)-pack(reference))/max(1,norm(pack(reference))),2e-9);
                end
                test.verifyEqual(actual.History.time,reference.History.time,'AbsTol',3e-15);
                test.verifyEqual(actual.History.time(end),0.02,'AbsTol',3e-15);
            end
        end

        function rebuildingAnAssembledLevelClearsTheEarlierAction(test)
            [config,prototype]=model('mixed',0.02);
            reference=mdemat.application.radiation.MmDgScheme(config=config);
            reference.initialize(prototype.copy());
            coarse=reference.L;
            coarseBytes=reference.Pattern.linearStorage.EstimatedCooBytes;
            % One immutable policy selects representations as the grid
            % changes; numerical configuration remains frozen throughout.
            config.linearAssemblyMaxBytes=2*coarseBytes;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            scheme.initialize(prototype.copy());
            test.verifyEqual(scheme.L,coarse);test.verifyEmpty(scheme.F);
            fine=scheme.initialize(prototype.refine(1));
            test.verifyEmpty(scheme.L);test.verifyClass(scheme.F,'function_handle');
            test.verifyGreaterThan(numel(pack(fine)),size(coarse,2));
            test.verifyNumElements(scheme.F(pack(fine),0),numel(pack(fine)));
            state=scheme.initialize(prototype.copy());
            test.verifyTrue(isnumeric(scheme.L));test.verifyEmpty(scheme.F);
            test.verifyEqual(scheme.L,coarse);
            test.verifySize(scheme.L,[numel(pack(state)),numel(pack(state))]);
        end

        function imexCannotSilentlyChangeItsImplicitPartition(test)
            [config,prototype]=model('mixed',0.02);config.tOdeIntName='ars222';
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            scheme.initialize(prototype.copy());test.verifyTrue(isnumeric(scheme.L));
            config.linearAssemblyMaxBytes=1;
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(prototype.copy()), ...
                'mdemat:radiation:UnsupportedBlockAction');
            config.tOdeIntName={'be','be'};config.tSplitName='strang';
            scheme=mdemat.application.radiation.MmDgScheme(config=config);
            test.verifyError(@()scheme.initialize(prototype.copy()), ...
                'mdemat:radiation:UnsupportedBlockAction');
        end

        function acceptedCheckpointRebuildsEitherRepresentation(test)
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            [config,prototype]=model('mixed',0.02);config.tOdeIntName='sdirk3';
            full=mdemat.application.radiation.MmDgScheme(config=config);
            expected=full.run(prototype.copy());
            for firstBudget=[1,2^30]
                config.linearAssemblyMaxBytes=firstBudget;
                first=mdemat.application.radiation.MmDgScheme(config=config);
                state=first.initialize(prototype.copy());
                state=advance(first,state);state=advance(first,state);
                filename=fullfile(folder.Folder,sprintf('checkpoint-%g.mat',firstBudget));
                first.saveCheckpoint(filename,state);
                record=mdemat.utils.io.readRecord(filename);
                test.verifyFalse(isfield(record.configuration.values,'linearAssemblyMaxBytes'));
                % This is also the old identity: saved configs have no newly
                % introduced resource-policy key, but their physics is intact.
                config.linearAssemblyMaxBytes=1+2^30-firstBudget;
                resumed=mdemat.application.radiation.MmDgScheme(config=config);
                restored=resumed.loadCkptState(filename,prototype.copy());
                actual=resumed.run(restored,resume=true);
                test.verifyLessThan(norm(pack(actual)-pack(expected))/max(1,norm(pack(expected))),2e-9);
                test.verifyEqual(actual.History.time,expected.History.time,'AbsTol',3e-15);
                test.verifyEqual(~isempty(resumed.F),config.linearAssemblyMaxBytes==1);
                test.verifyEqual(isempty(resumed.L),config.linearAssemblyMaxBytes==1);
            end
        end

        function resourceBudgetNeverChangesScientificIdentity(test)
            config=struct('dt',0.1,'epsilon',0.7,'source',@sin);
            keys={'dt','epsilon','source'};
            old=mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=keys);
            for budget=[1,2^30]
                config.linearAssemblyMaxBytes=budget;
                current=mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=keys);
                test.verifyEqual(current,old);
                saved=current;saved.values.linearAssemblyMaxBytes=budget;
                test.verifyEqual(mdemat.internal.checkpoint.normalizeCheckpointConfiguration(saved,modelKeys=keys),old);
            end
            config.epsilon=0.8;
            test.verifyNotEqual(mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=keys),old);
        end
    end
end

function [config,state]=model(layout,finalTime)
mesh=mdemat.data.mesh.Grid.uniform([0,0.5,0,0.25],[2,2]);
space=mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(2, 1,pattern='P'));
macro=mdemat.common.spm.angularSpace(2,2, ...
    reduction='topology',np=4);
micro=mdemat.custom.kinetic.angularSamples(2,4, ...
    reduction='topology');
nu=2;nv=4;
if strcmp(layout,'macro'),micro=[];nv=0;end
if strcmp(layout,'micro'),macro=[];nu=0;end
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',2,'xBasisOrder',2,'xBasisType','modal','xBasisPattern','P', ...
    'xPenaltyType',{{'boundary','right';'left',''}},'vDimReduction','topology', ...
    'nu',nu,'nv',nv,'E',1/(2*pi),'epsilon',0.7,'decomposition','', ...
    'timeScale',1,'scatteringScale',-1,'absorptionScale',1, ...
    'ic',@(x,v)(1+0.1*cos(2*pi*x(1,:))).*(1+0.2*v(1,:)), ...
    'bc',[],'scattering',1,'absorption',0.1, ...
    'source',@(x,v,t)(1+2*t).*(1+0.1*v(1,:)).*(1+0.2*cos(4*pi*x(1,:))), ...
    'tOdeIntName','be','tSplitName','','tFinal',finalTime,'dt',0.005,'cfl',[],'verbose',0);
end
function state=advance(scheme,state)
state=scheme.preStep(state);state=scheme.step(state);state=scheme.postStep(state);
end
function values=pack(state)
values=[state.Dofs.U(:);state.Dofs.G(:)];
end
