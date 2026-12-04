classdef TestDataFunctions < matlab.unittest.TestCase
    % Independent analytic references for the lightweight data contracts.
    methods (Test)
        function compositionUsesOuterJacobianAndPreservesBatches(test)
            innerMatrix = [1, 2, 0; 0, -1, 3];
            outer = mdemat.data.function.Product( ...
                mdemat.data.function.Linear([2, -1], offset=3), ...
                mdemat.data.function.Linear([1, 4], offset=-2));
            composition = mdemat.data.function.Composition(outer, ...
                mdemat.data.function.Linear(innerMatrix));
            points = [1, 2, -1; 3, -2, 1; -1, 0, 2];
            transformed = innerMatrix*points;
            first = [2, -1]*transformed+3;
            second = [1, 4]*transformed-2;
            expectedJacobian = zeros(1, 3, 3);
            for q = 1:3
                expectedJacobian(:, :, q) = ...
                    (second(q)*[2, -1]+first(q)*[1, 4])*innerMatrix;
            end
            test.verifyEqual(composition.eval(points), first.*second);
            test.verifyEqual(composition.jacobian(points), expectedJacobian);
            for axis = 1:3
                order = double((1:3) == axis);
                test.verifyEqual(composition.diff(points, order), ...
                    reshape(expectedJacobian(:, axis, :), 1, []));
            end
            reduced = mdemat.data.function.Composition( ...
                mdemat.data.function.Linear([2, 3]), ...
                mdemat.data.function.Linear([1; 4]));
            test.verifyEqual(reduced.diff([1, 2, 3], 1), [14, 14, 14]);
            test.verifyError(@() composition.diff(points, [2, 0, 0]), ...
                'mdemat:data:function:Composition:NotImplemented');
        end

        function gradientAndSamplingAxesAreExact(test)
            scalar = mdemat.data.function.Linear(3, offset=2);
            test.verifyEqual(scalar.gradient([1, 2, 3]), [3, 3, 3]);
            scalar = mdemat.data.function.Linear([2, -3, 4]);
            test.verifySize(scalar.gradient([1; 2; 3]), [3, 1]);
            points = reshape(1:18, [3, 2, 1, 3]);
            gradient = scalar.gradient(points);
            jacobian = scalar.jacobian(points);
            test.verifyEqual(size(gradient), [3, 2, 1, 3]);
            test.verifyEqual(size(jacobian), [1, 3, 2, 1, 3]);
            test.verifyEqual(gradient, repmat([2; -3; 4], [1, 2, 1, 3]));
            test.verifySize(scalar.eval(zeros(3, 0)), [1, 0]);
            test.verifySize(scalar.jacobian(zeros(3, 0)), [1, 3, 0]);
        end

        function zeroAndMixedDerivativesUseMathematicalOrders(test)
            first = mdemat.data.function.Linear([2, -3], offset=1);
            second = mdemat.data.function.Linear([4, 5], offset=-2);
            product = mdemat.data.function.Product(first, second);
            points = [1, 2, -1; 3, -2, 0];
            test.verifyEqual(product.diff(points, [0; 0]), product.eval(points));
            test.verifyEqual(product.diff(points, [1; 1]), -2*ones(1, 3));
            test.verifyEqual(product.diff(points, [2, 0]), 16*ones(1, 3));
            test.verifyEqual(product.diff(points, [2, 1]), zeros(1, 3));
            for order = {[0.5, 0], [1, Inf], [-1, 0], [NaN, 0]}
                test.verifyError(@() product.diff(points, order{1}), ...
                    'mdemat:data:function:Function:InvalidInput');
            end
            test.verifyError(@() product.diff(points, [10000, 10000]), ...
                'mdemat:data:function:Product:ExpansionTooLarge');
        end

        function invalidLeafOutputAndParametersFailAtBoundary(test)
            probe = BatchShapeProbe();
            test.verifyError(@() probe.eval(ones(2, 4)), ...
                'mdemat:data:function:Function:InvalidOutput');
            test.verifyError(@() probe.diff(ones(2, 4), [1, 0]), ...
                'mdemat:data:function:Function:InvalidOutput');
            test.verifyError(@() mdemat.data.function.Constant(2, ones(2)), ...
                'MATLAB:validators:mustBeVector');
            test.verifyError(@() mdemat.data.function.Linear(eye(2), offset=ones(2)), ...
                'mdemat:data:function:Linear:InvalidInput');
            value = mdemat.data.function.Constant(2, [1i; 3]);
            test.verifyEqual(value.Value, [1i; 3]);
            test.verifyEqual(value.diff(ones(2, 3), [2, 1]), complex(zeros(2, 3)));
        end

        function finiteFloatingParametersAndZeroOutputFamilies(test)
            test.verifyError(@() mdemat.data.function.Constant(1, Inf), ...
                'MATLAB:validators:mustBeFinite');
            test.verifyError(@() mdemat.data.function.Linear(Inf), ...
                'MATLAB:validators:mustBeFinite');
            test.verifyError(@() mdemat.data.function.Linear(1, offset=NaN), ...
                'MATLAB:validators:mustBeFinite');
            test.verifyError(@() mdemat.data.function.Linear(int32(1)), ...
                'MATLAB:validators:mustBeFloat');
            linear = mdemat.data.function.Linear(single([2, -3]), offset=single(1));
            test.verifyClass(linear.eval(single([1; 2])), 'single');
            test.verifyEqual(linear.eval(single([1; 2])), single(-3));
            empty = mdemat.data.function.CompiledOrthogonalBasis(0, 'normal_legendre');
            test.verifySize(empty.eval([1, 2, 3]), [0, 3]);
            test.verifySize(empty.diff([1, 2, 3], 7), [0, 3]);
            test.verifySize(empty.jacobian([1, 2, 3]), [0, 1, 3]);
            product = mdemat.data.function.Product(empty, mdemat.data.function.Constant(1, 2));
            test.verifyEqual(product.NCodims, 0);
            test.verifySize(product.eval([1, 2, 3]), [0, 3]);
            factors = mdemat.data.function.SeparableFunction( ...
                factors={empty, mdemat.data.function.Linear(2)}, pattern='P');
            test.verifySize(factors.eval([1, 2, 3; 4, 5, 6]), [0, 3]);
        end

        function separableModeAndPointOrderIsExplicit(test)
            first = mdemat.data.function.Linear([1; 2], offset=[0; 1]);
            second = mdemat.data.function.Linear([3; 4; 5], offset=[2; 3; 4]);
            kinds = {'', 'P', 'Q'};
            expectedValues = {[22; 30; 38; 55; 75; 95], [22; 55; 30], [22; 55; 30; 75]};
            expectedModes = {[1,1;1,2;1,3;2,1;2,2;2,3], ...
                [1,1;2,1;1,2], [1,1;2,1;1,2;2,2]};
            for k = 1:3
                basis = mdemat.data.function.SeparableFunction( ...
                    factors={first, second}, pattern=kinds{k});
                test.verifyEqual(basis.PatternKind, kinds{k});
                test.verifyEqual(basis.ModeIndices, expectedModes{k});
                test.verifyEqual(basis.eval([2; 3]), expectedValues{k});
                test.verifyEqual(basis.diff([2; 3], [0; 0]), expectedValues{k});
                test.verifySize(basis.eval({zeros(1, 0), 1:3}), [basis.NCodims, 0]);
            end
        end

        function gaussianNormalizationAndDerivativeRemainRepresentable(test)
            large = mdemat.data.function.Maxwellian(1, temperature=1e308);
            expected = 1/sqrt(1e308)/sqrt(2*pi);
            test.verifyEqual(large.eval(0), expected, RelTol=5e-14);
            test.verifyGreaterThan(large.eval(0), 0);
            tiny = mdemat.data.function.Maxwellian(1, temperature=1e-300);
            point = 50*sqrt(1e-300);
            test.verifyEqual(tiny.eval(point), 0);
            derivative = -exp(log(50)-log(1e-300)-0.5*log(2*pi)-1250);
            test.verifyEqual(tiny.diff(point, 1), derivative, RelTol=5e-13);
            test.verifyLessThan(tiny.diff(point, 1), 0);
        end

        function quadratureDerivativeUpdateIsAtomicAndUsesChartAxes(test)
            rule = mdemat.common.integrate.GaussLegendreRule(1);
            integral = mdemat.common.integrate.Integrator(rule);
            integral.setPoints(mdemat.data.geometry.Orthotope([-1, 1]), 3);
            integral.setPartials(mdemat.data.function.Linear(7), 1);
            old = integral.Partials;
            test.verifyError(@() integral.setPartials(mdemat.data.function.Maxwellian(1), 2), ...
                'MdeMat:Maxwellian:UnsupportedDerivative');
            test.verifyEqual(integral.Partials, old);
            surface = mdemat.common.integrate.Integrator( ...
                mdemat.common.integrate.GaussTrapezoidalRule(3, coord='stdsph'));
            surface.setPoints(mdemat.data.geometry.Sphere([0, 0, 0], 1), [3, 4]);
            surface.setPartials(mdemat.data.function.Linear([2, 3]), 1);
            test.verifyEqual(size(surface.Nodes, 1), 2);
            % Derivative set order is first coordinate, then second.
            test.verifyEqual(surface.Partials{1}, cat(3, 2*ones(1, 12), 3*ones(1, 12)));
        end

        function quadratureWeightUpdatesValidateBeforeCommit(test)
            integral = mdemat.common.integrate.Integrator( ...
                mdemat.common.integrate.GaussLegendreRule(1));
            integral.setPoints(mdemat.data.geometry.Orthotope([-3, 3]), 4);
            integrand = mdemat.data.function.Linear(1i, offset=1);
            integral.setValues(integrand);
            integral.setPartials(integrand, 1);
            oldWeights = integral.Weights;
            oldNodes = integral.Nodes;
            oldValues = integral.Values;
            oldPartials = integral.Partials;
            oldRule = integral.Rule;
            invalid = {@(x) [NaN, 1, 1, 1], @(x) [Inf, 1, 1, 1], ...
                @(x) (1+1i)*ones(1, 4), @(x) ones(2), @(x) ones(1, 3), ...
                @(x) realmax};
            identifiers = {'MATLAB:validators:mustBeFinite', ...
                'MATLAB:validators:mustBeFinite', 'MATLAB:validators:mustBeReal', ...
                'mdemat:common:quadrature:Integrator:InvalidWeightShape', ...
                'mdemat:common:quadrature:Integrator:InvalidWeightShape', ...
                'MATLAB:validators:mustBeFinite'};
            for index = 1:numel(invalid)
                % The last callback is finite; its product with the stored
                % weights overflows. The failed candidate must not commit.
                test.verifyError(@() integral.addWeightFunction(invalid{index}), ...
                    identifiers{index});
                test.verifyEqual(integral.Weights, oldWeights);
                test.verifyEqual(integral.Nodes, oldNodes);
                test.verifyEqual(integral.Values, oldValues);
                test.verifyEqual(integral.Partials, oldPartials);
                test.verifyEqual(integral.Rule, oldRule);
            end
            varying = integral.copy();
            varying.addWeightFunction(@(x) x.'/3);
            test.verifySize(varying.Weights, [1, 4]);
            test.verifyTrue(any(varying.Weights < 0) && any(varying.Weights > 0));
            % Integral_{-3}^3 (1+i*x)*(x/3) dx = 6i. Complex integrands
            % remain supported independently of the real signed weights.
            test.verifyEqual(varying.integrate(), 6i, AbsTol=2e-13);
            test.verifyEqual(integral.Weights, oldWeights);
            integral.addWeightFunction(@(x) -2);
            test.verifyEqual(integral.Weights, -2*oldWeights);
            test.verifyEqual(real(integral.integrate()), -12, AbsTol=8e-14);
            test.verifyEqual(imag(integral.integrate()), 0, AbsTol=8e-14);
            test.verifyEqual(integral.Values, oldValues);
            test.verifyEqual(integral.Partials, oldPartials);
            varying.addWeightFunction(@(x) 0);
            test.verifyEqual(varying.Weights, zeros(1, 4));
        end

        function kernelsAreCardinalAndNumericallyStable(test)
            cardinal = mdemat.data.function.CardinalKernelBasis([-1, 0, 1]);
            test.verifyEqual(cardinal.eval([-1, 0, 1]), eye(3));
            test.verifyEqual(cardinal.eval(0.5), [0.1; 0.6; 0.3], AbsTol=2e-15);
            test.verifyError(@() mdemat.data.function.CardinalKernelBasis([0, 0]), ...
                'MdeMat:CardinalKernel:DuplicateNodes');
            test.verifyError(@() cardinal.diff(0.5, 1), ...
                'mdemat:data:function:Function:NotImplemented');
            kernel = mdemat.data.function.RbfKernelBasis(0, kernel='multiquadric');
            test.verifyEqual(kernel.eval(1e200), 1e200, RelTol=5e-14);
            test.verifyEqual(kernel.diff(1e200, 1), 1, AbsTol=5e-14);
            test.verifyEqual(kernel.diff(0, 1), 0);
        end

        function modeLabelsHaveFamilySpecificMeaning(test)
            polynomial = mdemat.data.function.LegendreBasis(3);
            test.verifyEqual(polynomial.ModeLabels, (0:3).');
            trigonometric = mdemat.data.function.FourierBasis(2);
            test.verifyEqual(trigonometric.ModeLabels, [0; 1; -1; 2; -2]);
            test.verifyEqual(trigonometric.ModeDegrees, [0; 1; 1; 2; 2]);
            spherical = mdemat.data.function.SphericalHarmonicBasis(2);
            test.verifyEqual(spherical.ModeLabels, ...
                [0,0;1,0;1,1;1,-1;2,0;2,1;2,-1;2,2;2,-2]);
            compiled = mdemat.data.function.CompiledOrthogonalBasis(9, 'normal_spherical_harmonic');
            test.verifyEqual(compiled.ModeLabels, spherical.ModeLabels);
            info = spherical.modeInfo();
            test.verifyEqual(info.Coordinates, 'mu=cos(theta),phi');
            test.verifyEqual(info.Degrees, spherical.ModeDegrees);
            test.verifyTrue(info.MathematicsDeclared);
        end

        function derivedRecurrencesDeclareTheirOwnMathematicalContext(test)
            test.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(mfilename('fullpath'))));
            builtin = mdemat.data.function.LegendreBasis(2, isNormalized=true);
            info = builtin.modeInfo();
            test.verifyEqual(info.Domain, [-1, 1]);
            test.verifyTrue(info.IsNormalized); test.verifyTrue(info.MathematicsDeclared);
            derived = ScaledLegendreContextProbe(2, false);
            info = derived.modeInfo();
            test.verifyEmpty(info.Domain); test.verifyEmpty(info.IsNormalized);
            test.verifyEqual(info.Weight, 'unspecified');
            test.verifyFalse(info.MathematicsDeclared);
            test.verifyEqual(derived.diff(0, 1), [0; 2; 0]);
            declared = ScaledLegendreContextProbe(2, true); info = declared.modeInfo();
            test.verifyEqual(info.Domain, [-.5, .5]);
            test.verifyEqual(info.Weight, 'Lebesgue');
            test.verifyFalse(info.IsNormalized); test.verifyTrue(info.MathematicsDeclared);
            test.verifyEqual(declared.eval([-.5, .5]), [1, 1; -1, 1; 1, 1]);
        end
    end
end
