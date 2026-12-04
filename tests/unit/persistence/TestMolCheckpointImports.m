classdef TestMolCheckpointImports < matlab.unittest.TestCase
    %TESTMOLCHECKPOINTIMPORTS Resume value records without serializing runtime objects.
    methods (Test)
        function currentBaseMolIdentityRestoresCompleteBdfHistory(testCase)
            verifyRestart(testCase, false, 2);
        end

        function legacyBaseMolVersionOneRestoresCompleteBdfHistory(testCase)
            verifyRestart(testCase, true, 1);
        end

        function legacyBaseMolVersionTwoRestoresCompleteBdfHistory(testCase)
            verifyRestart(testCase, true, 2);
        end
    end
end

function verifyRestart(testCase, legacyIdentity, envelopeVersion)
fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
file = fullfile(fixture.Folder, 'base-mol-checkpoint.mat');
config = struct('tFinal', 0.3, 'dt', 0.1, 'tOdeIntName', 'bdf2');
original = mdemat.custom.execution.MolScheme(config=config);
space = mdemat.common.fem.Space( ...
    mdemat.data.mesh.Grid.uniform([0, 1], 2), ...
    mdemat.common.fem.orthotopeExpansion(1, 1));
state = mdemat.custom.execution.SpatialState(space);
initial = (1:space.NGlobalDofs).';
state.setDof('U', initial);
state.setCoefficient('rate', -ones(space.NGlobalDofs, 1));
times = zeros(1, 3);
for index = 1:2
    state.Dofs.U = acceptedStep(original.TDisc, state.Dofs.U);
    times(index+1) = original.TDisc.Time.Now;
end
state.setHistory('time', times);
expectedState = state.snapshot();
expectedWorkspace = mdemat.common.dae.structured.snapshotIntegrator(original.TDisc);
testCase.assertClass(original.TDisc, 'mdemat.common.dae.structured.Bdf2Integrator');
testCase.verifyEqual(original.TDisc.Time.Now, 0.2);
testCase.verifyEqual(original.TDisc.Time.Count, 3);
testCase.verifySize(expectedWorkspace.history, [1, 2]);
testCase.verifyTrue(all(cellfun(@(value) ~isempty(value), expectedWorkspace.history)));
testCase.verifyEqual(expectedWorkspace.acceptedStepSizes, [0.1, 0.1]);

% The concrete base owner can persist manually accepted TDisc steps. Running
% its intentionally unimplemented PDE initialize/step hooks is unnecessary.
original.saveCheckpoint(file, state);
record = mdemat.utils.io.readRecord(file);
testCase.verifyEqual(record.scheme, 'mdemat.custom.execution.MolScheme');
testCase.verifyEqual(record.state, expectedState);
testCase.verifyEqual(record.integrator, expectedWorkspace);
if legacyIdentity
    record.scheme = 'mdemat.internal.execution.MolScheme';
end
% Isolate the public envelope versions from independently versioned state and
% ODE descriptions: both accepted envelopes carry this complete numeric data.
record.schemaVersion = envelopeVersion;
mdemat.utils.io.writeRecord(file, record, overwrite=true);

resumed = mdemat.custom.execution.MolScheme(config=config);
restored = resumed.loadCkptState(file, mdemat.custom.execution.SpatialState(space));
testCase.verifyNotSameHandle(resumed.TDisc, original.TDisc);
testCase.verifyEqual(restored.snapshot(), expectedState);
testCase.verifyEqual(resumed.TDisc.Time, original.TDisc.Time);
testCase.verifyEqual(resumed.TDisc.U0, original.TDisc.U0);
testCase.verifyEqual(resumed.TDisc.AcceptedStepSizes, original.TDisc.AcceptedStepSizes);
testCase.verifyEqual(resumed.TDisc.alpha, original.TDisc.alpha);
testCase.verifyEqual(resumed.TDisc.beta, original.TDisc.beta);
testCase.verifyEqual(mdemat.common.dae.structured.snapshotIntegrator(resumed.TDisc), expectedWorkspace);
canonical = mdemat.custom.execution.readCheckpoint(file);
testCase.verifyEqual(canonical.scheme, 'mdemat.custom.execution.MolScheme');

% The next BDF2 solve requires both distinct pre-step states. Exact record
% equality plus the independent scalar recurrence catches dropped history.
uninterrupted = acceptedStep(original.TDisc, state.Dofs.U);
continued = acceptedStep(resumed.TDisc, restored.Dofs.U);
first = initial/1.1;
second = (4*first-initial)/3.2;
third = (4*second-first)/3.2;
testCase.verifyEqual(state.Dofs.U, second, 'AbsTol', 2e-13);
testCase.verifyEqual(continued, uninterrupted, 'AbsTol', 2e-13);
testCase.verifyEqual(continued, third, 'AbsTol', 2e-13);
testCase.verifyEqual(resumed.TDisc.Time, original.TDisc.Time);
testCase.verifyEqual(resumed.TDisc.Time.Now, 0.3);
testCase.verifyEqual(resumed.TDisc.Time.Count, 4);
testCase.verifyEqual(resumed.TDisc.U0, original.TDisc.U0);
testCase.verifyEqual(resumed.TDisc.AcceptedStepSizes, original.TDisc.AcceptedStepSizes);
testCase.verifyEmpty(which('mdemat.internal.execution.MolScheme'));
end

function value = acceptedStep(integrator, value)
integrator.setTimeStep(dt=0.1);
integrator.update(value);
value = integrator.step(L=-speye(numel(value)));
integrator.advance();
end
