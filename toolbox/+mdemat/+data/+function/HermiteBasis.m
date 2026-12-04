classdef HermiteBasis < mdemat.data.function.OrthogonalPolynomialBasis
    % HERMITEBASIS Hermite orthogonal basis functions.
    %
    %   HermiteBasis generates probabilist's Hermite polynomial basis
    %   functions up to a specified maximum degree. The basis functions are
    %   orthogonal on the interval (-∞, ∞) with weight function
    %   \f$ e^{-x^2/2}/\sqrt{2\pi} \f$.
    %
    %   The probabilist's Hermite polynomials satisfy the recurrence:
    %
    %   \f[
    %       H_{n+1}(x) = x \cdot H_n(x) - n \cdot H_{n-1}(x)
    %   \f]
    %
    % See also:
    %   mdemat.data.function.OrthogonalPolynomialBasis,
    %   mdemat.data.function.LegendreBasis

    methods
        function values = maxwellValues(obj, points, temperature, options)
            %MAXWELLVALUES Evaluate M_T(v) He_n(v/sqrt(T))/sqrt(n!).
            %   Each mode combines its scaled recurrence with the logarithmic
            %   Maxwellian before conversion to a floating-point value.
            %   derivativeOrder=k returns d^k/dv^k of the ORIGINAL modes.
            %   Temperature and rising factorials are fused before materializing
            %   a value; they must not overflow before multiplying a tiny mode.
            arguments
                obj
                points (1, :) double {mustBeReal, mustBeFinite}
                temperature (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 1
                options.derivativeOrder (1, 1) double {mustBeFinite, mustBeNonnegative, mustBeInteger} = 0
            end
            z = points/sqrt(temperature);
            finite = isfinite(z);
            derivative = options.derivativeOrder;
            logarithm = -0.5*log(2*pi)-0.5*z.^2-0.5*(derivative+1)*log(temperature);
            if all(finite)
                values = mdemat.data.function.HermiteBasis.weightedHermiteValues( ...
                    obj.MaxDegree,z,logarithm,obj.IsNormalized,derivative);
            else
                if obj.MaxDegree+derivative > flintmax || (obj.MaxDegree+derivative+1)*numel(z) > 2^25
                    error('mdemat:spectral:OutputBudget', 'Hermite evaluation exceeds the 256 MiB output budget.');
                end
                % Finite v/sqrt(T) overflow is far outside every retained
                % polynomial's Gaussian tail; its physical value rounds to 0.
                values = zeros(obj.NCodims,numel(z));
                values(:,finite) = mdemat.data.function.HermiteBasis.weightedHermiteValues( ...
                    obj.MaxDegree,z(finite),logarithm(finite),obj.IsNormalized,derivative);
            end
        end
    end

    methods (Static)
        function values = normalizedGaussianValues(maxDegree, points)
            %NORMALIZEDGAUSSIANVALUES sqrt(M_1(z))*He_n(z)/sqrt(n!).
            %   These Hermite functions are orthonormal for Lebesgue dz.
            arguments
                maxDegree (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
                points (1, :) double {mustBeReal, mustBeFinite}
            end
            logarithm = -0.25*log(2*pi)-0.25*points.^2;
            values = mdemat.data.function.HermiteBasis.weightedHermiteValues( ...
                maxDegree,points,logarithm,true,0);
        end
    end

    methods (Static, Access = private)
        function values = weightedHermiteValues(maxDegree, points, logEnvelope, isNormalized, derivative)
            % h_n=He_n/sqrt(n!). The active pair shares one exact binary
            % scale per point. Rescale BEFORE multiplying by z; never form a
            % huge unscaled polynomial or seed the recurrence with exp(-z^2).
            % Write each final weighted mode before any later rescaling, so
            % a higher requested degree cannot erase representable low modes.
            lastDegree = maxDegree+derivative;
            if lastDegree > flintmax || (lastDegree+1)*numel(points) > 2^25
                error('mdemat:spectral:OutputBudget', 'Hermite evaluation exceeds the 256 MiB output budget.');
            end
            values = zeros(maxDegree+1,numel(points));
            if isempty(points), return; end
            previous = zeros(size(points));
            current = ones(size(points));
            exponents = zeros(size(points));
            pointExponents = log2(max(1,abs(points)));
            direction = 1-2*mod(derivative,2);
            for degree = 0:lastDegree
                if degree >= derivative
                    logarithm = log(abs(current))+exponents*log(2)+logEnvelope;
                    if ~isNormalized
                        logarithm = logarithm+0.5*gammaln(degree+1);
                    elseif derivative > 0
                        logarithm = logarithm+0.5*(gammaln(degree+1)-gammaln(degree-derivative+1));
                    end
                    values(degree-derivative+1,:) = direction*sign(current).*exp(logarithm);
                end
                if degree == lastDegree, break; end
                magnitude = max(abs(previous),abs(current));
                shift = max(0,ceil(log2(magnitude)+pointExponents-450));
                previous = pow2(previous,-shift);
                current = pow2(current,-shift);
                exponents = exponents+shift;
                next = (points.*current-sqrt(degree)*previous)/sqrt(degree+1);
                previous = current;
                current = next;
            end
        end
    end

    methods (Access = protected)
        function Y = first(~, X)
            % FIRST Compute the first term.

            Y = ones(1, size(X, 2));
        end

        function [a, b, c] = computeCoefficients(obj, n)
            % COMPUTECOEFFICIENTS Compute Hermite recurrence coefficients.

            if obj.IsNormalized
                a = 1 / sqrt(n+1);
                b = 0;
                c = -sqrt(n/(n + 1));
            else
                a = 1;
                b = 0;
                c = -n;
            end
        end
    end
end
