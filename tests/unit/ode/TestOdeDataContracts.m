classdef TestOdeDataContracts < matlab.unittest.TestCase
    methods (Test)
        function transferMassSeparatesPhysicalAndAlgebraicAxes(test)
            factories = {@mdemat.common.dae.structured.Sdirk2Integrator, ...
                @mdemat.common.dae.structured.Ars111Integrator, @mdemat.common.dae.structured.Ssprk2Integrator};
            for index = 1:numel(factories)
                method = factories{index}(1);
                method.setTimeStep(dt=0.1);
                method.update([1; 2; 3; 0]);
                value = method.step(M=mdemat.custom.sldg.transferEquation(@transfer), L=sparse(3, 3), ...
                    P=sparse(3, 1), A=[1, -2, 1], B=2, C=0);
                test.verifyEqual(value, [1.1; 2.1; 3.1; 0], 'AbsTol', 3e-14);
                test.verifyEqual(method.Time.Now, 0);
                method.advance();
                test.verifyEqual(method.Time.Now, 0.1);
            end
        end

        function finalConstraintUsesCurrentTimeAndFullStateCallbacks(test)
            factories = {@mdemat.common.dae.structured.BeIntegrator, @mdemat.common.dae.structured.Bdf2Integrator, ...
                @mdemat.common.dae.structured.Sdirk2Integrator, @mdemat.common.dae.structured.Ars111Integrator, ...
                @mdemat.common.dae.structured.Exrk4Integrator};
            physical = [1; 2; 3];
            for index = 1:numel(factories)
                method = factories{index}(1);
                % This isolates the callback's time/full-state contract at
                % the accuracy asserted below, rather than the default solve tolerance.
                method.NonlinearTolerance = 1e-13;
                method.setTimeStep(dt=0.1);
                method.update([physical; 0]);
                value = method.step(M=speye(3), L=sparse(3, 3), P=sparse(3, 1), ...
                    A=@(u, t) [1+t+0*u(1), 2, -1], ...
                    B=@(u, t) 2-t+0*u(end), C=@(u, t) 4+t+0*u(2));
                expected = (4.1-[1.1, 2, -1]*physical)/1.9;
                test.verifyEqual(value(1:3), physical, 'AbsTol', 2e-13);
                test.verifyEqual(value(4), expected, 'AbsTol', 2e-12);
            end
        end

        function stateDependentConstraintIsSolvedAtTheReturnedMultiplier(test)
            factories = {@mdemat.common.dae.structured.BeIntegrator, @mdemat.common.dae.structured.Bdf2Integrator, ...
                @mdemat.common.dae.structured.Sdirk2Integrator, @mdemat.common.dae.structured.Ars111Integrator, ...
                @mdemat.common.dae.structured.Ssprk2Integrator};
            for index = 1:numel(factories)
                method = factories{index}(1);
                method.setTimeStep(dt=0.1);
                method.update([1; 0]);
                value = method.step(M=1, L=0, P=0, A=1, ...
                    B=@(u, ~) 1+u(end)^2/10, C=3.8);
                % lambda + lambda^3/10 = 2.8 has the unique real root 2.
                test.verifyEqual(value, [1; 2], 'AbsTol', 2e-10);
                test.verifyLessThan(abs(value(1)+(1+value(2)^2/10)*value(2)-3.8), 2e-11);
            end
        end

        function numericConstraintAndCouplingChangesInvalidateFactors(test)
            factories = {@mdemat.common.dae.structured.BeIntegrator, @mdemat.common.dae.structured.Sdirk2Integrator, ...
                @mdemat.common.dae.structured.Ars111Integrator, @mdemat.common.dae.structured.Exrk4Integrator};
            h = 0.1;
            for index = 1:numel(factories)
                method = factories{index}(1);
                value = [1; 0];
                expected = 1;
                for phase = 1:2
                    mass = phase+1;
                    coupling = phase;
                    left = phase+1;
                    right = phase+3;
                    source = phase/4;
                    method.setTimeStep(dt=h);
                    method.update(value);
                    value = method.step(M=mass, L=0, P=coupling, A=left, B=right, C=source);
                    z = -h*coupling*left/(mass*right);
                    equilibrium = source/left;
                    expected = equilibrium+stability(method, z)*(expected-equilibrium);
                    test.verifyEqual(value(1), expected, 'AbsTol', 3e-13);
                    test.verifyEqual(value(2), (source-left*expected)/right, 'AbsTol', 3e-13);
                    method.advance();
                end
            end
        end

        function rhsOnlyConstraintChangesAreNotCached(test)
            method = mdemat.common.dae.structured.BeIntegrator(1);
            value = [1; 0];
            for source = [1, 3]
                method.setTimeStep(dt=0.1);
                method.update(value);
                value = method.step(M=1, L=0, P=0, A=2, B=4, C=source);
                test.verifyEqual(value, [1; (source-2)/4], 'AbsTol', 1e-14);
                method.advance();
            end
        end

        function frozenV1MethodRecordsRestoreWithoutOldTimelineClasses(test)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            files = dir(fullfile(root, 'tests', 'fixtures', 'records', 'ode-*.mat'));
            test.assertEqual(numel(files), 19, 'Use the fixed pre-change records, not regenerated fixtures.');
            for index = 1:numel(files)
                old = mdemat.utils.io.readRecord(fullfile(files(index).folder, files(index).name));
                test.verifyEqual(old.schemaVersion, 1);
                if isfield(old,'factors') && ~isempty(old.factors)
                    restored=mdemat.common.splitting.restoreIntegrator(old);
                else
                    restored=mdemat.common.dae.structured.restoreIntegrator(old);
                end
                test.verifyEqual(restored.Time.Now, old.timeline.Now);
                test.verifyEqual(restored.Time.Count, old.timeline.Count);
                test.verifyEqual(restored.Time.Next, restored.Time.Now);
                test.verifyEqual(restored.AcceptedStepSizes, old.timeline.StepSizeQueue(2:end));
                if isa(restored, 'mdemat.common.dae.structured.ConstrainedIntegrator')
                    test.verifyEqual(restored.U0, old.history);
                    test.verifyEqual(restored.MRhs, old.massRhs);
                end
                current = restored.snapshot();
                test.verifyEqual(current.schemaVersion, 3);
                test.verifyFalse(isfield(current, 'timeline'));
            end
        end

        function matrixEvolutionRejectsStagnantTimeBeforeCallingRhs(test)
            initial = mdemat.data.lowrank.MatrixFactors(1, 1, 1);
            interval = [1e16, 1e16+4];
            test.verifyError(@() mdemat.common.lowrank.evolveFixedRank( ...
                initial, @unexpectedRhs, interval, 1), 'mdemat:execution:NoTimeProgress');
            test.verifyError(@() mdemat.common.lowrank.evolveAdaptive( ...
                initial, @unexpectedRhs, interval, 1), 'mdemat:execution:NoTimeProgress');
        end

        function legacyRkNameRetainsItsExplicitTableau(test)
            method = mdemat.common.dae.structured.HeunIntegrator(1);
            test.verifyEqual(method.A, [0, 0; 2/3, 0]);
            test.verifyEqual(method.b, [1/4, 3/4]);
            test.verifyEqual(method.c, [0, 2/3]);
            test.verifyEqual(sum(method.b), 1);
            test.verifyEqual(method.b*method.c.', 1/2);
        end

        function savedGenericTableauCannotAllocateAnUnboundedWorkspace(test)
            record = mdemat.common.dae.structured.snapshotIntegrator(mdemat.common.dae.structured.Sdirk2Integrator(1));
            record.method = 'DirkIntegrator';
            record.nStages = 1e12;
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(record), ...
                'mdemat:ode:InvalidCheckpoint');
        end

        function acceptedHistoryMustBeChronologicallyRealizable(test)
            method = mdemat.common.dae.structured.Bdf2Integrator(1);
            for index = 1:2
                method.setTimeStep(dt=0.1);
                method.update(1);
                method.step(L=0);
                method.advance();
            end
            record = mdemat.common.dae.structured.snapshotIntegrator(method);
            bad = record; bad.acceptedStepSizes = [0.3, 0.1];
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
            bad = record; bad.acceptedStepSizes = [0.05, 0.1];
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(bad), ...
                'mdemat:ode:InvalidCheckpoint');
            method.setTimeStep(dt=0.1); method.update(1);
            method.step(L=0); method.advance();
            restored = mdemat.common.dae.structured.restoreIntegrator(mdemat.common.dae.structured.snapshotIntegrator(method));
            test.verifyEqual(restored.Time, method.Time);
        end

        function historyValidationIsIndependentOfTheAbsoluteTimeOrigin(test)
            initial = 1e16;
            method = mdemat.common.dae.structured.BeIntegrator(initial+2);
            method.restoreTime(mdemat.common.execution.timeData(initial+2, initial=initial), 0);
            method.setTimeStep(dt=2); method.update(1);
            method.step(L=0); method.advance();
            record = mdemat.common.dae.structured.snapshotIntegrator(method);
            test.verifyEqual(record.acceptedStepSizes, 2);
            record.acceptedStepSizes = 0.1;
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(record), ...
                'mdemat:ode:InvalidCheckpoint');
        end

        function legacyNumericClocksNormalizeWithoutChangingSolutionPayloads(test)
            root = fileparts(fileparts(fileparts(fileparts(mfilename('fullpath')))));
            old = mdemat.utils.io.readRecord(fullfile(root, 'tests', 'fixtures', ...
                'records', 'ode-BeIntegrator.mat'));
            old.timeline.Final = single(0.5);
            old.timeline.StepSizeQueue = single(old.timeline.StepSizeQueue);
            old.timeline.OldStepSizeQueue = single(old.timeline.OldStepSizeQueue);
            restored = mdemat.common.dae.structured.restoreIntegrator(old);
            test.verifyClass(restored.Time.Final, 'double');
            test.verifyEqual(restored.Time.Final, 0.5);
            test.verifyEqual(restored.U0, old.history);

            old.timeline.Final = uint16(1);
            old.timeline.Now = uint16(0); old.timeline.Next = uint16(0);
            old.timeline.Count = uint8(1); old.timeline.NSteps = uint8(1);
            old.timeline.StepSizeQueue = uint8([0, 0]);
            old.timeline.OldStepSizeQueue = uint8([0, 0]);
            old.nSteps = uint8(1); old.nStages = uint8(1);
            old.history{1} = single([1; 2]);
            restored = mdemat.common.dae.structured.restoreIntegrator(old);
            test.verifyEqual(restored.Time, mdemat.common.execution.timeData(1));
            test.verifyClass(restored.U0{1}, 'single');
            test.verifyEqual(restored.U0, old.history);

            old.timeline.Final = uint64(flintmax)+uint64(1);
            test.verifyError(@() mdemat.common.dae.structured.restoreIntegrator(old), ...
                'mdemat:ode:InvalidCheckpoint');
        end
    end
end

function [lift, mass] = transfer(to, from)
lift = (to-from)*ones(3, 1);
mass = speye(3);
end

function factor = stability(method, z)
% Independently solve the declared linear stage system, rather than execute
% the method's stage engine. This tests the actual cached system identity.
if isa(method, 'mdemat.common.dae.structured.BeIntegrator')
    factor = 1/(1-z);
elseif isa(method, 'mdemat.common.dae.structured.ImexrkIntegrator')
    factor = 1+z*method.bI*((eye(size(method.AI))-z*method.AI)\ones(size(method.AI, 1), 1));
else
    factor = 1+z*method.b*((eye(size(method.A))-z*method.A)\ones(size(method.A, 1), 1));
end
end

function value = unexpectedRhs(varargin) %#ok<STOUT,INUSD>
error('mdemat:test:UnexpectedRhs', 'No RHS should run when time cannot progress.');
end
