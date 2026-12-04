classdef TestStatePersistence < matlab.unittest.TestCase
    properties
        Folder
    end
    methods (TestMethodSetup)
        function temporaryDestination(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.Folder = fixture.Folder;
        end
    end
    methods (Test)
        function everyStateKindRoundtripsWithItsActualRepresentation(testCase)
            x = spatialSpace();
            v =  ...
                mdemat.common.spm.hermiteSpace(1, 4, temperature=0.7);
            macro = mdemat.common.spm.angularSpace(1, 2, reduction='symmetry');
            micro = mdemat.common.spm.angularSpace(1, 3, reduction='symmetry');
            velocity = mdemat.custom.kinetic.WeightedSumSpace(macro, micro, ...
                lhsWeight=[1; 0.1], rhsWeight=[0.01; 0.02; 0.03]);
            states = {mdemat.custom.execution.State(), mdemat.custom.execution.SpatialState(x), ...
                mdemat.custom.execution.KineticState(x, v), ...
                mdemat.application.plasma.HermiteState(x, v), ...
                mdemat.application.plasma.ApHermiteState(x, v), ...
                mdemat.application.radiation.MacroMicroState(x, velocity)};
            loaders = {@mdemat.custom.execution.State.load, @mdemat.custom.execution.SpatialState.load, ...
                @mdemat.custom.execution.KineticState.load, @mdemat.application.plasma.HermiteState.load, ...
                @mdemat.application.plasma.ApHermiteState.load, ...
                @mdemat.application.radiation.MacroMicroState.load};
            for index = 1:numel(states)
                state = states{index};
                state.setDof('sample', reshape(1:2*x.NGlobalDofs, [], 2) + 1i/7);
                state.setCoefficient('constant', 0.7);
                state.setHistory('time', [0; 0.1]);
                state.setHistory('mass', [1; 1]);
                if isa(state, 'mdemat.application.radiation.MacroMicroState')
                    state.setDecomposition('partial');
                    state.Cache = struct('ignoredCallback', @sin);
                    state.Status = state.IsAllComputed;
                end
                for extension = {'.mat', '.json'}
                    file = fullfile(testCase.Folder, sprintf('state-%d%s', index, extension{1}));
                    state.save(file);
                    rebuilt = loaders{index}(file);
                    testCase.verifyClass(rebuilt, class(state));
                    testCase.verifyEqual(rebuilt.Dofs, state.Dofs);
                    testCase.verifyEqual(rebuilt.Coefs, state.Coefs);
                    testCase.verifyEqual(rebuilt.History, state.History);
                    testCase.verifyEqual(rebuilt.snapshot(), state.snapshot());
                    if isa(rebuilt, 'mdemat.custom.execution.SpatialState')
                        testCase.verifyNotSameHandle(rebuilt.XDisc, state.XDisc);
                        sample = rebuilt.XDisc.eval(0.1, rebuilt.Dofs.sample);
                        testCase.verifyEqual(sample, state.XDisc.eval(0.1, state.Dofs.sample));
                    end
                    if isa(rebuilt, 'mdemat.application.radiation.MacroMicroState')
                        testCase.verifyEmpty(rebuilt.Cache);
                        testCase.verifyEqual(rebuilt.Status, uint8(0));
                        testCase.verifyEqual(rebuilt.Decomposition, state.Decomposition);
                        testCase.verifyEqual(rebuilt.VDisc.Weights, state.VDisc.Weights);
                    end
                end
            end
        end

        function callbacksRequireExplicitOmissionAndRebinding(testCase)
            state = mdemat.custom.execution.State();
            state.setCoefficient('source', @(x) 3*x.^2);
            file = fullfile(testCase.Folder, 'callbacks.mat');
            testCase.verifyError(@() state.save(file), 'mdemat:persistence:UnsupportedCallback');
            testCase.verifyFalse(isfile(file));
            state.save(file, omitCallbacks=true);
            testCase.verifyError(@() mdemat.custom.execution.State.load(file), ...
                'mdemat:persistence:CallbacksRequired');
            rebuilt = mdemat.custom.execution.State.load(file, ...
                callbacks=struct('source', @(x) 3*x.^2));
            testCase.verifyEqual(rebuilt.Coefs.source([1, 2]), [3, 12]);
            testCase.verifyError(@() mdemat.custom.execution.State.load(file, ...
                callbacks=struct('source', @sin, 'extra', @cos)), ...
                'mdemat:persistence:CallbacksRequired');
        end

        function overwriteAndInvalidSnapshotLeaveExistingDataIntact(testCase)
            state = mdemat.custom.execution.SpatialState(spatialSpace());
            state.setDof('u', ones(state.XDisc.NGlobalDofs, 1));
            file = fullfile(testCase.Folder, 'state.json');
            state.save(file);
            original = fileread(file);
            testCase.verifyError(@() state.save(file), 'mdemat:io:FileExists');
            % Bind a valid user-defined basis by construction. Structural
            % links are read-only; unsupported persistence still fails before
            % replacing any existing output file.
            testsRoot=fileparts(fileparts(fileparts(mfilename('fullpath'))));
            testCase.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(testsRoot,'regression','solvers')));
            old = state.XDisc.Element;
            basis = PhaseBasis(old.Basis,1);
            approximation = mdemat.common.spm.SpectralSpace(basis,[],[],[],representation='modal');
            approximation.Mass = old.Mass;
            approximation.Design = old.Design;
            element = mdemat.common.fem.Element(old.Geometry, approximation.Basis, ...
                old.Volume.copy(), arrayfun(@(rule) rule.copy(),old.Flux), representation=approximation.RepresentationType, mass=approximation.Mass, design=approximation.Design);
            state.XDisc = mdemat.common.fem.Space(state.XDisc.Mesh,element);
            testCase.verifyError(@() state.save(file, overwrite=true), ...
                'mdemat:persistence:UnsupportedRepresentation');
            testCase.verifyEqual(fileread(file), original);
            rebuilt = mdemat.custom.execution.SpatialState.load(file);
            testCase.verifyEqual(rebuilt.Dofs.u, ones(rebuilt.XDisc.NGlobalDofs, 1));
        end

        function invalidDofPackingAndWrongStateKindAreRejected(testCase)
            state = mdemat.custom.execution.SpatialState(spatialSpace());
            record = state.snapshot(); record.dofs.u = ones(2, 1);
            testCase.verifyError(@() mdemat.custom.execution.SpatialState.fromRecord(record), ...
                'mdemat:persistence:InvalidState');
            testCase.verifyError(@() mdemat.custom.execution.State.fromRecord(state.snapshot()), ...
                'mdemat:persistence:InvalidState');
            record = state.snapshot(); record.spaces.x.type = 'arbitrary.class';
            testCase.verifyError(@() mdemat.custom.execution.SpatialState.fromRecord(record), ...
                'mdemat:persistence:UnsupportedTag');
        end

        function opaqueLegacyMatFilesAreNotLoaded(testCase)
            file = fullfile(testCase.Folder, 'opaque.mat');
            state = struct('xDisc', spatialSpace(), 'dofs', struct());
            save(file, 'state');
            testCase.verifyError(@() mdemat.custom.execution.SpatialState.load(file), ...
                'mdemat:io:InvalidRecord');
        end
    end
end

function space = spatialSpace()
space = mdemat.common.fem.Space( ...
    mdemat.data.mesh.Grid.uniform([0, 1], 3), ...
    mdemat.common.fem.orthotopeExpansion(1, 2));
end
