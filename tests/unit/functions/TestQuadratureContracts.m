classdef TestQuadratureContracts < matlab.unittest.TestCase
    methods (Test)
        function seededTensorFactorsUseIndependentDrawsAndPreserveRng(test)
            before = rng;
            rule = mdemat.common.integrate.MonteCarloOrthotopeRule(2, seed=17);
            [points, weights] = rule.generate(mdemat.data.geometry.Orthotope([0, 1, 0, 1]), [1, 1]);
            test.verifyNotEqual(points(1), points(2));
            test.verifyEqual(weights, 1);
            test.verifyEqual(rng, before);
            test.verifyEqual(rule.generate(mdemat.data.geometry.Orthotope([0, 1, 0, 1]), [1, 1]), points);
        end
        function countShapeAndTensorWorkspaceHaveBudgets(test)
            rule = mdemat.common.integrate.GaussLegendreRule(2);
            geometry = mdemat.data.geometry.Orthotope([0, 1, 0, 1]);
            test.verifyError(@() rule.generate(geometry, [2, 3; 4, 5]), 'MATLAB:validators:mustBeVector');
            test.verifyError(@() rule.generate(geometry, [10000, 10000]), 'mdemat:quadrature:PointBudget');
        end
        function globalGaussianMeasureCannotBeCompositeSplit(test)
            rule = mdemat.common.integrate.GaussHermiteRule(1);
            levels = mdemat.common.integrate.MultiLevelIntegrator(rule, nLevels=2);
            test.verifyError(@() levels.setPoints(mdemat.data.geometry.Orthotope([0, 1]), 3), ...
                'mdemat:quadrature:IncompatibleCompositeMeasure');
            test.verifyEmpty(levels.Integrators(1).Nodes);
            test.verifyError(@() rule.generateOnBoundary(mdemat.data.geometry.Orthotope([0, 0]), 3), ...
                'mdemat:quadrature:IncompatibleBoundaryMeasure');
            single = mdemat.common.integrate.MultiLevelIntegrator(rule, nLevels=1);
            single.setPoints(mdemat.data.geometry.Orthotope([0, 1]), 3);
            test.verifyEqual(single.integrate(@(x) ones(1, size(x, 2))), 1, AbsTol=2e-15);
        end
        function workspaceNodeChangesInvalidateSamplesAndSetDataIsAtomic(test)
            workspace = mdemat.common.integrate.Integrator(mdemat.common.integrate.GaussLegendreRule(1));
            workspace.setData([-1, 1], [1, 1]);
            workspace.setValues(@(x) x.^2);
            oldNodes = workspace.Nodes; oldValues = workspace.Values;
            test.verifyError(@() workspace.setData([0, 1], [1, NaN]), 'MATLAB:validators:mustBeFinite');
            test.verifyEqual(workspace.Nodes, oldNodes); test.verifyEqual(workspace.Values, oldValues);
            copied = workspace.copy(); copied.Nodes = [0, 1];
            test.verifyEmpty(copied.Values);
            test.verifyEqual(workspace.Values, oldValues);
        end
        function compositeUpdatesCommitAllLevelsTogether(test)
            levels = mdemat.common.integrate.MultiLevelIntegrator(mdemat.common.integrate.GaussLegendreRule(1));
            levels.setPoints(mdemat.data.geometry.Orthotope([0, 1]), 2);
            levels.setValues(@(x) ones(1, size(x, 2)));
            test.verifyError(@() levels.setValues(@failFineLevel), 'mdemat:test:FineLevel');
            test.verifyEqual(levels.Integrators(1).Values, [1, 1]);
            test.verifyEqual(levels.integrate(), 1, AbsTol=2e-15);
        end
        function degeneratePointSphereCarriesOnePointMass(test)
            geometry = mdemat.data.geometry.Sphere(2, 0);
            [points, weights] = mdemat.common.integrate.GaussTrapezoidalRule(1).generate(geometry, 2);
            test.verifyEqual(points, [2, 2]); test.verifyEqual(sum(weights), 1);
            [~, weights] = mdemat.common.integrate.MonteCarloSphereRule(1, seed=5).generate(geometry, 8);
            test.verifyEqual(sum(weights), 1);
        end
        function intervalMapRetainsFiniteExtremeNodesAndWeights(test)
            [points, weights] = mdemat.common.integrate.GaussLegendreRule(1).generate( ...
                mdemat.data.geometry.Orthotope([-realmax, realmax]), 2);
            test.verifyTrue(all(isfinite(points))); test.verifyTrue(all(isfinite(weights)));
            test.verifyEqual(points/realmax, [-1, 1]/sqrt(3), AbsTol=3e-15);
            test.verifyEqual(weights/realmax, [1, 1], AbsTol=3e-15);
        end
    end
end
function values = failFineLevel(points)
if size(points, 2) > 2, error('mdemat:test:FineLevel', 'Controlled fine-level failure.'); end
values = zeros(1, size(points, 2));
end
