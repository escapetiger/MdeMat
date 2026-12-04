classdef TestCheckpointLayoutOwnership < matlab.unittest.TestCase
    methods (Test)
        function acceptedLayoutIsDerivedWithoutInitializingThePrototype(test)
            [config,prototype]=model();before=prototype.snapshot();
            original=mdemat.application.radiation.MmDgScheme(config=config);
            state=original.initialize(prototype.copy());
            original.preStep(state);original.step(state);original.postStep(state);
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            filename=fullfile(folder.Folder,'accepted.mat');original.saveCheckpoint(filename,state);
            resumed=mdemat.application.radiation.MmDgScheme(config=config);
            restored=resumed.loadCkptState(filename,prototype);
            test.verifyEqual(restored.snapshot(),state.snapshot());
            test.verifyEqual(prototype.snapshot(),before);
            test.verifyEqual(restored.Decomposition,[0,1,1]);
            test.verifyEqual(restored.VDisc.RhsWeight,.7*ones(2,1));
            test.verifyEqual(resumed.TDisc.Time.Now,.01);
        end
        function tamperedLayoutStillFailsStrictParameterValidationAtomically(test)
            [config,prototype]=model();before=prototype.snapshot();
            original=mdemat.application.radiation.MmDgScheme(config=config);
            state=original.initialize(prototype.copy());
            original.preStep(state);original.step(state);original.postStep(state);
            folder=test.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            valid=fullfile(folder.Folder,'valid.mat');original.saveCheckpoint(valid,state);
            record=mdemat.utils.io.readRecord(valid);
            record.state.parameters.decomposition=[0,2,2];
            filename=fullfile(folder.Folder,'wrong.mat');mdemat.utils.io.writeRecord(filename,record);
            resumed=mdemat.application.radiation.MmDgScheme(config=config);
            clock=resumed.TDisc.Time;history=resumed.TDisc.U0;
            test.verifyError(@()resumed.loadCkptState(filename,prototype),'mdemat:persistence:StateIdentity');
            test.verifyEqual(prototype.snapshot(),before);
            test.verifyEqual(resumed.TDisc.Time,clock);test.verifyEqual(resumed.TDisc.U0,history);
        end
    end
end
function [config,state]=model()
space=mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0,1],2), ...
    mdemat.common.fem.orthotopeExpansion(1,0,pattern='P'));
macro=mdemat.common.spm.angularSpace(1,1,reduction='topology');
micro=mdemat.custom.kinetic.angularSamples(1,2,reduction='topology');
state=mdemat.application.radiation.MacroMicroState(space,mdemat.custom.kinetic.WeightedSumSpace(macro,micro));
config=struct('nDims',1,'nu',1,'nv',2,'E',.5,'vDimReduction','topology', ...
    'epsilon',.7,'decomposition','full','timeScale',1,'scatteringScale',-1, ...
    'absorptionScale',1,'scattering',.7,'absorption',[],'source',[],'ic',1, ...
    'bc',[],'xBasisOrder',1,'xBasisType','modal','xBasisPattern','P', ...
    'tOdeIntName','be','tFinal',.02,'dt',.01,'cfl',[],'verbose',0);
end
