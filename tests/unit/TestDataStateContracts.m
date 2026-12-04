classdef TestDataStateContracts < matlab.unittest.TestCase
    methods (Test)
        function selectedLayoutSurvivesStructFieldPermutation(test)
            state = mdemat.custom.execution.SpatialState(makeSpace());
            n = state.XDisc.NGlobalDofs;
            a = (1:n).'; b = a+10;
            state.Dofs = struct('a', a, 'b', b, 'derived', ones(n, 3));
            layout = state.coefficientLayout(["b", "a"]);
            state.Dofs = orderfields(state.Dofs, {'derived', 'b', 'a'});
            decoded = state.historyDofs([b; a], layout);
            test.verifyEqual(decoded, struct('b', b, 'a', a));
            test.verifyFalse(isfield(decoded, 'derived'));
            state.Dofs.b = [b, b];
            test.verifyError(@() state.historyDofs([b; a], layout), 'mdemat:state:InvalidHistory');
        end

        function numericSnapshotDoesNotShareMutableState(test)
            state = mdemat.custom.execution.State();
            state.Dofs.u = sparse([1, 2i]);
            state.Coefs.a = 3;
            record = state.snapshot();
            state.Dofs.u(1) = 9;
            test.verifyEqual(record.dofs.u, sparse([1, 2i]));
            state.History.bad = @sin;
            test.verifyError(@() state.snapshot(), 'mdemat:persistence:InvalidState');
        end

        function containersRejectInvalidPublicAssignments(test)
            state = mdemat.custom.execution.State();
            rejected = false;
            try
                state.Dofs = 17;
            catch
                rejected = true;
            end
            test.verifyTrue(rejected);
            test.verifyEqual(state.Dofs, struct());
        end

        function concreteStateRequiresSlotsAndModeAxes(test)
            record = mdemat.utils.io.readRecord(fixture('state-hermite.mat'));
            missing = record; missing.dofs = rmfield(missing.dofs, 'D');
            test.verifyError(@() mdemat.application.plasma.HermiteState.fromRecord(missing), ...
                'mdemat:persistence:InvalidState');
            state = mdemat.application.plasma.HermiteState.fromRecord(record);
            state.Dofs.D = zeros(state.NXDofs, state.NVDofs+1);
            test.verifyError(@() state.snapshot(), 'mdemat:persistence:InvalidState');
        end

        function failedDiagnosticDoesNotAppendPartialHistory(test)
            state = mdemat.application.radiation.MacroMicroState.load(fixture('state-macro-micro.mat'));
            state.Dofs.U = ones(state.NXDofs, state.NVMacroDofs);
            state.Dofs.G = ones(state.NXDofs+1, state.NVMicroDofs);
            before = state.History;
            rejected = false;
            try
                state.updateHistory(0.1);
            catch
                rejected = true;
            end
            test.verifyTrue(rejected);
            test.verifyEqual(state.History, before);
        end

        function snapshotRejectsInvalidModalMetadata(test)
            state = mdemat.application.radiation.MacroMicroState.load(fixture('state-macro-micro.mat'));
            state.Levels = -ones(size(state.Levels));
            test.verifyError(@() state.snapshot(), 'mdemat:persistence:InvalidState');
            state = mdemat.application.radiation.MacroMicroState.load(fixture('state-macro-micro.mat'));
            state.Decomposition = nan(size(state.Levels));
            test.verifyError(@() state.snapshot(), 'mdemat:persistence:InvalidState');
        end

        function tinyDomainsMustStillMatchForInterlevelAssessment(test)
            element = mdemat.common.fem.orthotopeExpansion(1, 0);
            coarse = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0, 1e-18], 1), element);
            fine = mdemat.common.fem.Space( ...
                mdemat.data.mesh.Grid.uniform([0, 2e-18], 1), element);
            test.verifyError(@() mdemat.common.fem.nestedSamplingPlan(fine, coarse, 2), ...
                'mdemat:analysis:NonNestedMesh');
            matching = coarse.refine(1);
            plan = mdemat.common.fem.nestedSamplingPlan(matching, coarse, 2);
            test.verifyEqual(sum(plan.Weights), 1e-18, 'RelTol', 1e-14);
        end

        function mutableSpaceReplacementCannotProduceAnUnreadableSnapshot(test)
            spatial = mdemat.custom.execution.SpatialState(makeSpace());
            velocity =  ...
                mdemat.common.spm.hermiteSpace(1, 4);
            test.verifyError(@() replaceSpatial(spatial,velocity), 'mdemat:fem:InvalidXDisc');
            kinetic = mdemat.custom.execution.KineticState(makeSpace(), velocity);
            invalid = mdemat.data.mesh.Grid.uniform([0,1],2);
            test.verifyError(@() replaceVelocity(kinetic,invalid), 'mdemat:fem:InvalidVDisc');
            macro = mdemat.application.radiation.MacroMicroState.load(fixture('state-macro-micro.mat'));
            macro.VDisc = velocity;
            test.verifyError(@() macro.snapshot(), 'mdemat:persistence:InvalidState');
        end
    end
end

function space = makeSpace()
space = mdemat.common.fem.Space(mdemat.data.mesh.Grid.uniform([0, 1], 2), ...
    mdemat.common.fem.orthotopeExpansion(1, 0));
end

function file = fixture(name)
file = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'fixtures', 'records', name);
end

function replaceSpatial(state,space)
state.XDisc=space;
end
function replaceVelocity(state,space)
state.VDisc=space;
end
