classdef TestGanapolOrientedIntegration < matlab.unittest.TestCase
    % Mathematical orientation and the actual defaults' near-origin branch.
    methods (TestClassSetup)
        function useTheRetainedReferenceHelpers(test)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'third_party','ganapol')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'third_party','ganapol', 'utils')));
            test.assertTrue(strcmpi(which('gaussint'), ...
                fullfile(root, 'third_party','ganapol', 'utils', 'gaussint.m')));
        end
    end
    methods (Test)
        function constantsAndOddEvenPolynomialsKeepOrientation(test)
            intervals = [2, -1; -1, 2; 1, -1; -1, 1];
            for interval = intervals.'
                a = interval(1); b = interval(2);
                for degree = 0:5
                    expected = (b^(degree+1)-a^(degree+1))/(degree+1);
                    actual = gaussint(@(x)x.^degree, a, b, 3);
                    test.verifyEqual(actual, expected, ...
                        'AbsTol', 4e-13*max(1, abs(expected)));
                end
            end
        end

        function complexArrayCallbackRetainsShapeAndSignedIntegral(test)
            integrand = @(x)[x^2, 1i*x^3; x, 1];
            expected = [-3, -3.75i; -1.5, -3];
            reverse = gaussint(integrand, 2, -1, 3);
            forward = gaussint(integrand, -1, 2, 3);
            test.verifySize(reverse, [2, 2]);
            test.verifyEqual(reverse, expected, 'AbsTol', 4e-13);
            test.verifyEqual(reverse, -forward, 'AbsTol', 4e-13);
        end

        function zeroIntervalIsScalarZeroWithoutCallbackSideEffects(test)
            calls = 0;
            value = gaussint(@singular, .7, .7, 4);
            test.verifyEqual(value, 0);
            test.verifySize(value, [1, 1]);
            test.verifyEqual(calls, 0);
            test.verifyEqual(gaussint(@(x)[NaN, Inf], 0, 0, 3), 0);
            % Domain errors must still be checked before the empty integral.
            test.verifyTrue(rejects(@()gaussint(@(x)Inf, 0, 0, 0)));
            test.verifyTrue(rejects(@()gaussint(@(x)Inf, NaN, NaN, 3)));
            function output = singular(~)
                calls = calls+1;
                output = Inf;
            end
        end

        function positiveMeasureRuleRetainsItsExistingDomain(test)
            test.verifyError(@()gausslegd(3, 2, -1, false), ...
                'mdemat:ganapol:Interval');
            test.verifyError(@()gausslegd(3, 1, 1, true), ...
                'mdemat:ganapol:Interval');
            [~, weights] = gausslegd(3, -1, 2, false);
            test.verifyGreaterThan(weights, zeros(3, 1));
            test.verifyEqual(sum(weights), 3, 'AbsTol', 3e-14);
            [~, weights] = gausslegd(3, 1, 1, false);
            test.verifyEqual(weights, zeros(3, 1));
        end

        function allDefaultNearOriginSamplesRespectEvenAndOddParity(test)
            % These are the literal full grids of vc, vf/vmu and step.
            points = [linspace(-5, 5, 200), linspace(-2, 2, 200), ...
                linspace(-3, 3, 200)];
            points = unique(points(points >= -.1 & points < 0));
            test.verifyNotEmpty(points);
            even = @(k)pi./(k.^2+4);
            odd = @(k)-1i*pi*k./(1+k.^2);
            for x = points
                evenNegative = cifft(even, x, 10, .45);
                evenPositive = cifft(even, -x, 10, .45);
                oddNegative = cifft(odd, x, 10, .45);
                oddPositive = cifft(odd, -x, 10, .45);
                test.verifyTrue(all(isfinite([evenNegative, evenPositive, ...
                    oddNegative, oddPositive])));
                test.verifyEqual(evenNegative, evenPositive, 'AbsTol', 3e-12);
                test.verifyEqual(oddNegative, -oddPositive, 'AbsTol', 3e-12);
            end
        end

        function signedTransformsMatchIndependentClosedForms(test)
            for x = [-1, -.1, .1, 1]
                even = cifft(@(k)pi./(k.^2+4), x, 20, .45);
                odd = cifft(@(k)-1i*pi*k./(1+k.^2), x, 20, .45);
                test.verifyEqual(even, pi*exp(-2*abs(x))/4, 'AbsTol', 4e-6);
                test.verifyEqual(odd, pi*sign(x)*exp(-abs(x))/2, 'AbsTol', 4e-6);
            end
        end

        function zeroCoordinateStillIntegratesTheWholeTransformOnce(test)
            for order = [0, 10, 20]
                for acceleration = [0, .45, 1]
                    value = cifft(@(k)pi./(k.^2+4), 0, order, acceleration);
                    test.verifyEqual(value, pi/4, 'AbsTol', 2e-12);
                end
            end
        end
    end
end

function value = rejects(callback)
value = false;
try
    callback();
catch
    value = true;
end
end
