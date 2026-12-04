classdef TestGanapolP3SpectralReferences < matlab.unittest.TestCase
    % Independent finite-angle P3 algebra and radial-inversion contracts.
    % These references concern the full 30-angle resolvent at c>0, including
    % its uncollided part; no exact-ballistic term is subtracted or added.
    methods (TestClassSetup)
        function enableGanapolReferences(test)
            root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'third_party','ganapol')));
            test.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                fullfile(root, 'third_party','ganapol', 'utils')));
        end
    end

    methods (Test)
        function p3MomentFormulaMatchesDirectAngularResolvent(test)
            % The production Fourier evaluator is nested and has no public
            % k-domain API. Check its original four-moment formula directly;
            % the next two tests exercise the public radial evaluator.
            phase = [1, 0.5, 0.3, 0.2];
            for scattering = [0.1, 0.9]
                [mu, w, q, angular] = finiteAngleData(scattering, phase);
                sourceP = legdval(0:3, mu).';
                collision = diag(scattering*(1:2:7).*phase);
                test.verifyEqual(sum(w), 2, AbsTol=2e-14);
                test.verifyEqual(q.'*(angular\q), 1/(1-scattering), ...
                    AbsTol=2e-12);
                for k = [-17, -0.1, 0, 0.7, 9]
                    denominator = 1+1i*k*mu;
                    moments = (sourceP.*(w./denominator).')*sourceP.'/2;
                    source = sourceP*(w./denominator)/2;
                    fourMoment = (eye(4)-moments*collision)\source;
                    directAngular = q.'*((angular+1i*k*diag(mu))\q);
                    test.verifyEqual(fourMoment(1), directAngular, ...
                        AbsTol=2e-12);
                    test.verifyEqual(imag(directAngular), 0, AbsTol=5e-13);
                end
            end
        end

        function p3SphereMatchesFiniteAngleYukawaKernels(test)
            radius = [0.05, 2];
            phase = [1, 0.5, 0.3, 0.2];
            for scattering = [0.1, 0.9]
                [scale, beta, certificate] = finiteAnglePoles(scattering, phase);
                test.verifyLessThan(certificate.PairScaleError, 2e-12);
                test.verifyLessThan(certificate.PairWeightError, 2e-12);
                test.verifyLessThan(certificate.RelativeEigenResidual, 5e-13);
                test.verifyEqual(sum(beta), 1/(1-scattering), AbsTol=2e-12);
                expected = sphereKernel(radius, scale, beta);
                [actual, report] = ganapolReference(radius, Geometry="sphere", ...
                    ScatteringRatio=scattering, Phase=phase, ...
                    AngularPoints=30, FourierOrder=10);
                test.verifyEqual(report.AngularPoints, 30);
                test.verifyEqual(report.FourierOrder, 10);
                % Fixed-parameter Fourier regressions, not continuum-error
                % bounds. Existing full native curves characterize these
                % two radii separately; do not hide the small far-field scale.
                test.verifyEqual(actual(1), expected(1), AbsTol=4e-5);
                test.verifyEqual(actual(2), expected(2), AbsTol=1e-6);
            end
        end

        function p3CylinderSeparatesFourierAndOuterProjectionErrors(test)
            radius = [1/180, 0.05];
            phase = [1, 0.5, 0.3, 0.2];
            [scale, beta] = finiteAnglePoles(0.1, phase);
            [t, w] = gausslegd(32, 0, 1, false);
            projected32 = zeros(size(radius));
            for index = 1:numel(radius)
                radial = hypot(radius(index), t./(1-t));
                projected32(index) = 2*sum(w.*sphereKernel(radial, scale, beta) ...
                    ./(1-t).^2);
            end
            actual = ganapolReference(radius, Geometry="cylinder", ...
                ScatteringRatio=0.1, Phase=phase, AngularPoints=30, ...
                FourierOrder=10, ProjectionPoints=32);
            % Compare the native Fourier sphere through the SAME outer rule.
            % The continuous projection has a separate, exact finite-angle
            % K0 representation; its 32-point error is not a production bug.
            test.verifyEqual(actual, projected32, AbsTol=2e-5);
            exact2D = cylinderKernel(radius, scale, beta);
            fullLine = 2*integral(@(z) sphereKernel( ...
                hypot(radius(1), z), scale, beta), 0, Inf, ...
                AbsTol=2e-10, RelTol=2e-11);
            test.verifyEqual(fullLine, exact2D(1), AbsTol=3e-9);
            test.verifyGreaterThan(abs(projected32(1)-exact2D(1)), 1e-3);
        end
    end
end

function [mu, w, q, angular] = finiteAngleData(scattering, phase)
% The benchmark rule integrates [-1,1], so sum(w)=2 and q=sqrt(w/2).
% P_l is written explicitly here, independently of the source legdval path.
[mu, w] = gausslegd(30, -1, 1, false);
mu = mu(:); w = w(:); q = sqrt(w/2);
P = [ones(size(mu)), mu, (3*mu.^2-1)/2, (5*mu.^3-3*mu)/2];
weighted = q.*P;
kernel = weighted*diag((1:2:7).*phase)*weighted.';
angular = eye(30)-scattering*kernel;
end

function [scale, beta, certificate] = finiteAnglePoles(scattering, phase)
% For the tested phase 0<=f_l<=1, the four weighted Legendre columns
% are orthogonal and A=I-cK is SPD. Reflection pairs the spectrum of
% L\diag(mu)/L.' into +/-s with equal source weights.
[mu, ~, q, angular] = finiteAngleData(scattering, phase);
lower = chol(angular, 'lower');
B = lower\diag(mu)/lower.';
B = (B+B.')/2;
[vectors, values] = eig(B, 'vector');
[values, order] = sort(values);
vectors = vectors(:, order);
alpha = (vectors.'*(lower\q)).^2;
negative = flipud(find(values<0));
positive = find(values>0);
assert(numel(positive)==15 && numel(negative)==15, ...
    'mdemat:tests:GanapolSpectrum', 'Expected 15 nonzero reflected pole pairs.');
scale = (values(positive)-values(negative))/2;
beta = alpha(positive)+alpha(negative);
certificate = struct( ...
    'PairScaleError', max(abs(values(positive)+values(negative))), ...
    'PairWeightError', max(abs(alpha(positive)-alpha(negative))), ...
    'RelativeEigenResidual', norm(B*vectors-vectors*diag(values), 'fro')/norm(B, 'fro'));
end

function values = sphereKernel(radius, scale, beta)
shape = size(radius);
radius = radius(:).';
values = sum(beta./(4*pi*scale.^2).*exp(-radius./scale), 1)./radius;
values = reshape(values, shape);
end

function values = cylinderKernel(radius, scale, beta)
shape = size(radius);
radius = radius(:).';
values = sum(beta./(2*pi*scale.^2).*besselk(0, radius./scale), 1);
values = reshape(values, shape);
end
