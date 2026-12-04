classdef TestNumericRecordImports < matlab.unittest.TestCase
    % Fixed numeric records test import and mathematical continuation contracts.
    methods (Test)
        function frozenStateKindsRetainValues(test)
            loaders = {@mdemat.custom.execution.State.fromRecord, ...
                @mdemat.custom.execution.SpatialState.fromRecord, @mdemat.custom.execution.KineticState.fromRecord, ...
                @mdemat.application.plasma.HermiteState.fromRecord, ...
                @mdemat.application.plasma.ApHermiteState.fromRecord, ...
                @mdemat.application.radiation.MacroMicroState.fromRecord};
            kinds = {'base', 'spatial', 'kinetic', 'hermite', 'ap-hermite', 'macro-micro'};
            for k = 1:numel(kinds)
                record = mdemat.utils.io.readRecord(fixture(['state-', kinds{k}, '.mat']));
                state = loaders{k}(record);
                test.verifyEqual(state.Dofs, record.dofs);
                test.verifyEqual(state.Coefs, record.coefs);
                test.verifyEqual(state.History, record.history);
                rebuilt = loaders{k}(state.snapshot());
                test.verifyEqual(rebuilt.snapshot(), state.snapshot());
            end
        end

        function fixedSpaceTagsReadWithTheirMathematicalParameters(test)
            files = dir(fixture('space-*.mat'));
            for k = 1:numel(files)
                record = mdemat.utils.io.readRecord(fullfile(files(k).folder, files(k).name));
                space = mdemat.custom.execution.State.restoreRepresentation(record);
                restored = mdemat.custom.execution.State.restoreRepresentation(mdemat.custom.execution.State.describeRepresentation(space));
                test.verifyEqual(mdemat.custom.execution.State.describeRepresentation(restored), ...
                    mdemat.custom.execution.State.describeRepresentation(space));
                if strcmp(record.type, 'mesh.uniform')
                    test.verifyEqual(space.Resolution, record.data.resolution);
                    test.verifyEqual(space.Boundary, record.data.boundary);
                    test.verifyTrue(space.IsUniform);
                end
            end
        end

        function fixedFunctionValuesSurviveRenamedProperties(test)
            constant = mdemat.custom.execution.State.restoreRepresentation(mdemat.utils.io.readRecord(fixture('space-08.mat')));
            linear = mdemat.custom.execution.State.restoreRepresentation(mdemat.utils.io.readRecord(fixture('space-09.mat')));
            x = [0, 2, -1; 1, -1, 3];
            test.verifyEqual(constant.eval(x), repmat([1+2i; -3i], 1, 3));
            test.verifyEqual(linear.eval(x), [1, 1i; 0, 2]*x+[1; -2i]);
        end

        function acceptedOldBdfAndSplitHistoriesContinueTheSameTrajectory(test)
            data = mdemat.utils.io.readRecord(fixture('history-bdf.mat'));
            test.verifyEqual(data.Record.schemaVersion, 1);
            integrator = mdemat.common.dae.structured.restoreIntegrator(data.Record);
            test.verifyEqual(integrator.U0, data.Record.history);
            test.verifyEqual(integrator.MRhs, data.Record.massRhs);
            oldTime = integrator.Time.Now;
            integrator.setTimeStep(dt=data.NextStep);
            integrator.update(data.Value);
            value = integrator.step(M=@(t) (1+t)*speye(2));
            integrator.advance();
            test.verifyEqual(value, data.Expected, 'AbsTol', 2e-13);
            test.verifyEqual(value, data.Value*(1+oldTime)/(1+oldTime+data.NextStep), 'AbsTol', 2e-13);

            data = mdemat.utils.io.readRecord(fixture('history-strang.mat'));
            test.verifyEqual(data.Record.schemaVersion, 1);
            integrator = mdemat.common.splitting.restoreIntegrator(data.Record);
            integrator.setTimeStep(dt=data.NextStep);
            integrator.update(data.Value);
            value = integrator.step(L={[0, 1; -1, 0], [-0.3, 0.4; 0, -0.7]});
            integrator.advance();
            test.verifyEqual(value, data.Expected, 'AbsTol', 2e-13);
        end
    end
end

function file = fixture(name)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
file = fullfile(root, 'fixtures', 'records', name);
end
