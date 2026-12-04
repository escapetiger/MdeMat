classdef TestSpectralContracts < matlab.unittest.TestCase
    methods (Test)
        function polynomialDerivativesIncludeEndpointsAndAllOrders(test)
            x = [-1, -0.3, 0, 0.7, 1];
            basis = mdemat.data.function.LegendreBasis(3);
            test.verifyEqual(basis.diff(x, 1), [zeros(size(x)); ones(size(x)); 3*x; (15*x.^2-3)/2], AbsTol=5e-15);
            test.verifyEqual(basis.diff(x, 3), [zeros(3, numel(x)); 15*ones(size(x))], AbsTol=5e-15);
            test.verifyEqual(basis.diff(x, 4), zeros(4, numel(x)));
            hermite = mdemat.data.function.HermiteBasis(3, isNormalized=true);
            test.verifyEqual(hermite.diff(x, 1), [zeros(size(x)); ones(size(x)); sqrt(2)*x; sqrt(3/2)*(x.^2-1)], AbsTol=5e-15);
        end
        function fourierDerivativesUseThePhysicalInterval(test)
            lower = -2; upper = 5; x = [-2, 0, 4];
            basis = mdemat.data.function.FourierBasis(2, lower=lower, upper=upper, isNormalized=true);
            omega = 2*pi/(upper-lower); theta = omega*(x-lower); factor = sqrt(2/(upper-lower));
            expected = [zeros(size(x)); -factor*omega*sin(theta); factor*omega*cos(theta); ...
                -factor*2*omega*sin(2*theta); factor*2*omega*cos(2*theta)];
            test.verifyEqual(basis.diff(x, 1), expected, AbsTol=8e-15);
        end
        function normalizedHighDegreeSphericalModesRemainFiniteAndBounded(test)
            basis = mdemat.data.function.SphericalHarmonicBasis(160, isNormalized=true);
            values = basis.eval([0.2; 0.3]);
            test.verifyTrue(all(isfinite(values)));
            test.verifyEqual(sum(values(160^2+1:161^2).^2), 321/(4*pi), RelTol=2e-12);
            low = mdemat.data.function.SphericalHarmonicBasis(1, isNormalized=true);
            test.verifyEqual(low.eval([0.2; 0.3]), [1/sqrt(4*pi); sqrt(3/(4*pi))*[0.2; sqrt(0.96)*cos(0.3); sqrt(0.96)*sin(0.3)]], AbsTol=2e-15);
        end
        function gaussianContractionsRetainHighModesWithoutReciprocalDensity(test)
            data = mdemat.common.integrate.GaussHermiteRule.standardData(641);
            test.verifyTrue(all(isfinite(data.LogProbabilityWeights)));
            test.verifyTrue(all(isfinite(data.WeightedBasis), 'all'));
            test.verifyEqual(sum(data.ProbabilityWeights), 1, AbsTol=3e-15);
            test.verifyEqual(data.WeightedBasis*data.WeightedBasis.', eye(641), AbsTol=3e-10);
            test.verifyGreaterThan(nnz(data.ProbabilityWeights == 0), 0);
        end
        function maxwellHermitePhysicalValuesRespectTemperature(test)
            temperature = 0.7; x = [-2, 0, 1.3]; z = x/sqrt(temperature);
            density = exp(-z.^2/2)/sqrt(2*pi*temperature);
            expected = [density; density.*z; density.*(z.^2-1)/sqrt(2)];
            basis = mdemat.data.function.HermiteBasis(2, isNormalized=true);
            test.verifyEqual(basis.maxwellValues(x, temperature), expected, RelTol=3e-15, AbsTol=2e-16);
            high = mdemat.data.function.HermiteBasis(639, isNormalized=true);
            values = high.maxwellValues([-49, 0, 49], 1);
            test.verifyTrue(all(isfinite(values), 'all'));
            test.verifyGreaterThan(norm(values(:, 1)), 0);
        end
        function scaledHermiteEvaluationRetainsRepresentableHighModeValues(test)
            % Independent reference: exact integer He_n(z), exact n!, then
            % 120-digit Decimal Gaussian exp/sqrt (not binary64 recurrence).
            values = mdemat.data.function.HermiteBasis.normalizedGaussianValues(1024,[-63,63]);
            odd = 0.2293720891063945305127716960546421;
            even = -0.2352167754115414585944301876988824;
            test.verifyEqual(values(1024,:),[odd,-odd],RelTol=3e-12);
            test.verifyEqual(values(1025,:),[even,even],RelTol=3e-12);
            low = mdemat.data.function.HermiteBasis.normalizedGaussianValues(2,[-3,0,3,63]);
            high = mdemat.data.function.HermiteBasis.normalizedGaussianValues(1024,[-3,0,3,63]);
            test.verifyEqual(high(1:3,:),low,AbsTol=0);
            normalized = mdemat.data.function.HermiteBasis(1024,isNormalized=true);
            temperature = 1e-300;
            physical = normalized.maxwellValues(63*sqrt(temperature),temperature);
            test.verifyEqual(physical(end),-1.750748070323483693904944723947246e-282,RelTol=3e-11);
            % A Gaussian-function intermediate is below realmin*eps here,
            % while the unnormalized physical mode itself is representable.
            unnormalized = mdemat.data.function.HermiteBasis(1024,isNormalized=false);
            physical = unnormalized.maxwellValues(100);
            test.verifyEqual(physical(end),3.510455841322939895911065944478754e-150,RelTol=3e-11);
            prefix = mdemat.data.function.HermiteBasis(1000,isNormalized=false);
            test.verifyEqual(physical(1:1001),prefix.maxwellValues(100),AbsTol=0);
        end
        function normalizedGaussianMomentsHaveScalarMaximumOrder(test)
            test.verifyEqual(mdemat.common.spm.gaussianHermiteMoments(4, 0, 1), [1, 0, 0, 0, 0]);
            test.verifyEqual(mdemat.common.spm.gaussianHermiteMoments(2, 2, 0), [1, 2, 3/sqrt(2)], AbsTol=2e-15);
        end
        function physicalHermiteDerivativesFuseTemperatureAndFactorials(test)
            basis = mdemat.data.function.HermiteBasis(1021,isNormalized=true);
            temperature = 1e-300;
            physical = basis.maxwellValues(63*sqrt(temperature),temperature,derivativeOrder=3);
            % Exact He_1024(63),1021! and Decimal Gaussian/temperature powers.
            test.verifyEqual(physical(end),5.728447001209177039569177040371989e172,RelTol=3e-11);
            unnormalized = mdemat.data.function.HermiteBasis(1021,isNormalized=false);
            physical = unnormalized.maxwellValues(100,1,derivativeOrder=3);
            test.verifyEqual(physical(end),-3.510455841322939895911065944478754e-150,RelTol=3e-11);
            temperature = 0.7; points = [-0.4,0,0.3];
            density = exp(-points.^2/(2*temperature))/sqrt(2*pi*temperature);
            oracle = [density.*(3*points/temperature^2-points.^3/temperature^3); ...
                density/sqrt(temperature).*(-points.^4/temperature^3+6*points.^2/temperature^2-3/temperature)];
            for normalized = [false,true]
                low = mdemat.data.function.HermiteBasis(1,isNormalized=normalized);
                test.verifyEqual(low.maxwellValues(points,temperature,derivativeOrder=3), ...
                    oracle,RelTol=8e-14,AbsTol=3e-15);
            end
        end
    end
end
