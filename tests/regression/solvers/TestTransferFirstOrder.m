classdef TestTransferFirstOrder < matlab.unittest.TestCase
    % First-order coupling is consistent even though generic high RK order is not.
    methods (Test)
        function scalarTransferAndReactionRetainFirstOrder(test)
            factories = {@mdemat.common.dae.structured.FeIntegrator, @mdemat.common.dae.structured.BeIntegrator, ...
                @mdemat.common.dae.structured.Ars111Integrator};
            for method = 1:numel(factories)
                errors = zeros(1, 3);
                for level = 1:3
                    workspace = factories{method}(1);
                    value = evolve(workspace, 1, 20*2^(level-1), @scalarTransfer, -0.4);
                    errors(level) = abs(value-exp(0.6));
                end
                rates = log2(errors(1:2)./errors(2:3));
                test.verifyGreaterThan(rates, [0.85, 0.85]);
                test.verifyLessThan(rates, [1.15, 1.15]);
            end
        end

        function genericEulerTablesHaveTheSameCertifiedUpdate(test)
            explicit = mdemat.common.dae.structured.ExrkIntegrator(1, 1);
            explicit.configureCoefficients(struct('A',0,'b',1,'c',0));
            implicit = mdemat.common.dae.structured.DirkIntegrator(1, 1);
            implicit.configureCoefficients(struct('A',1,'b',1,'c',1));
            workspaces = {explicit, implicit};
            for index = 1:2
                workspace = workspaces{index}; workspace.setTimeStep(dt=0.1); workspace.update(1);
                value = workspace.step(M=mdemat.custom.sldg.transferEquation(@scalarTransfer), L=-0.4);
                if index == 1, expected = exp(0.1)-0.04;
                else, expected = exp(0.1)/1.04;
                end
                test.verifyEqual(value, expected, AbsTol=3e-15);
            end
        end

        function noncommutingMatrixCouplingHasAnIndependentExponentialOracle(test)
            A = [0, 1; -2, -0.1]; B = [-0.4, 0.5; 0, -1];
            test.assertGreaterThan(norm(A*B-B*A, 'fro'), 0.1);
            initial = [1; -0.3]; final = 0.6;
            expected = expm(final*(A+B))*initial;
            factories = {@mdemat.common.dae.structured.FeIntegrator, @mdemat.common.dae.structured.BeIntegrator, ...
                @mdemat.common.dae.structured.Ars111Integrator};
            for method = 1:numel(factories)
                errors = zeros(1, 3);
                for level = 1:3
                    workspace = factories{method}(final);
                    value = evolve(workspace, initial, 12*2^(level-1), @matrixTransfer, B);
                    errors(level) = norm(value-expected);
                end
                rates = log2(errors(1:2)./errors(2:3));
                test.verifyGreaterThan(rates, [0.8, 0.8]);
                test.verifyLessThan(rates, [1.2, 1.2]);
            end
            function [lift, transfer] = matrixTransfer(to, from)
                lift = zeros(2, 1); transfer = expm((to-from)*A);
            end
        end
    end
end

function value = evolve(workspace, initial, count, transfer, reaction)
value = initial; dt = (workspace.Time.Final-workspace.Time.Initial)/count;
while ~workspace.IsFinished
    workspace.setTimeStep(dt=dt); workspace.update(value);
    value = workspace.step(M=mdemat.custom.sldg.transferEquation(transfer), L=reaction);
    workspace.advance();
end
end
function [lift, transfer] = scalarTransfer(to, from)
lift = 0; transfer = exp(to-from);
end
