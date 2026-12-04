classdef LegendreBasis < mdemat.common.symbolic.OrthogonalPolynomialBasis
    % LEGENDREBASIS Legendre orthogonal basis functions.
    %
    %   LegendreBasis generates Legendre polynomial basis functions up to
    %   a specified maximum degree. The basis functions are orthogonal on
    %   the interval [-1, 1] with uniform weight function.
    %
    %   The Legendre polynomials satisfy the three-term recurrence
    %   relation:
    %
    %   \f[
    %       P_{n+1}(x) = \frac{(2n+1)x \cdot P_n(x) - n \cdot
    %       P_{n-1}(x)}{n+1}
    %   \f]
    %
    % See also:
    %   mdemat.common.symbolic.OrthogonalPolynomialBasis,
    %   mdemat.common.symbolic.ChebyshevBasis

    properties (SetAccess = protected)
        Lower % Lower bound
        Upper % Upper bound
    end

    methods
        function obj = LegendreBasis(variables, maxDegree, options)
            % LEGENDREBASIS Construct Legendre basis functions.
            %
            %   obj = LegendreBasis(variables, maxDegree) creates Legendre
            %   basis functions using the specified @a variables up to @a
            %   maxDegree on the domain \f$[-1, 1]\f$.
            %
            %   obj = LegendreBasis(variables, maxDegree,
            %   isNormalized=true) creates orthonormal Legendre basis
            %   functions.
            %
            %   obj = LegendreBasis(variables, maxDegree, lower=a, upper=b)
            %   creates basis functions on the domain \f$[a, b]\f$.

            arguments
                variables {mustBeA(variables, 'sym')}
                maxDegree (1, 1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized (1, 1) logical = false
                options.isMonic (1, 1) logical = false
                options.maxModes (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 513
                options.lower (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = -1
                options.upper (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = 1
            end

            obj = obj@mdemat.common.symbolic.OrthogonalPolynomialBasis( ...
                variables, maxDegree, options);
            assert(options.upper>options.lower,'MdeMat:Symbolic:Interval','Polynomial interval bounds must be strictly ordered.');
            obj.Lower=options.lower;obj.Upper=options.upper;
            if strcmp(class(obj),'mdemat.common.symbolic.LegendreBasis')
                obj.computeExpressions();
            end
        end
    end

    methods (Access = protected)
        function [a, b, c] = computeCoefficients(~, n)
            % COMPUTECOEFFICIENTS Compute Legendre recurrence coefficients.

            a = (2 * n + 1) / (n + 1);
            b = 0;
            c = -n / (n + 1);
        end

        function normalizer = computeNormalizer(obj, n)
            % COMPUTENORMALIZER Compute Legendre normalizer.

            normalizer = sqrt(2*n+1) / sqrt(sym(obj.Upper)-sym(obj.Lower));
        end

        function x = transform(obj, x)
            % TRANSFORM Transform variable to polynomial's canonical domain.
            %
            %   x = transform(x) transforms @a x to the canonical domain
            %   for the specific polynomial family.

            l = sym(obj.Upper)-sym(obj.Lower);
            c = (sym(obj.Upper)+sym(obj.Lower))/2;
            x = 2 * (x - c) / l;
        end
    end
end
