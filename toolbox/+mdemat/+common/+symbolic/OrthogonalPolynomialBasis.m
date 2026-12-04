classdef (Abstract) OrthogonalPolynomialBasis < mdemat.data.function.SymbolicFunction
    % ORTHOGONALPOLYNOMIALBASIS Abstract base class for orthogonal
    % polynomial basis functions.
    %
    %   OrthogonalPolynomialBasis provides a unified framework for
    %   generating orthogonal polynomial basis functions using three-term
    %   recurrence relations. Concrete subclasses implement specific
    %   polynomial families such as Legendre, Chebyshev, and Hermite
    %   polynomials.
    %
    %   The three-term recurrence relation has the general form:
    %
    %   \f[
    %       P_{n+1}(x) = (A_n \cdot x + B_n) \cdot P_n(x) + C_n \cdot
    %       P_{n-1}(x)
    %   \f]
    %
    % See also:
    %   mdemat.common.symbolic.LegendreBasis, mdemat.common.symbolic.ChebyshevBasis,
    %   mdemat.common.symbolic.HermiteBasis

    properties (SetAccess = protected)
        MaxDegree % Maximum polynomial degree
        IsNormalized % Flag for orthonormal basis functions
        IsMonic % Flag for monic polynomials
    end

    methods
        function obj = OrthogonalPolynomialBasis(variables, maxDegree, options)
            % ORTHOGONALPOLYNOMIALBASIS Construct orthogonal polynomial
            % basis functions.
            %
            %   obj = OrthogonalPolynomialBasis(variables, maxDegree)
            %   creates orthogonal polynomial basis functions using the
            %   specified @a variables up to @a maxDegree.

            arguments
                variables {mustBeA(variables, 'sym')}
                maxDegree (1, 1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options struct = struct()
            end

            assert(isscalar(variables), 'mdemat:symbolic:Variables', 'This basis requires exactly one symbolic variable.');
            obj = obj@mdemat.data.function.SymbolicFunction(variables);
            if ~isfield(options, 'maxModes'), options.maxModes = 513; end
            assert(maxDegree+1 <= options.maxModes, 'mdemat:symbolic:GenerationBudget', ...
                'Polynomial generation exceeds maxModes; raise the explicit budget if intended.');
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
            obj.IsMonic = options.isMonic;
            assert(isscalar(obj.IsMonic) && isscalar(obj.IsNormalized) && ...
                ~(obj.IsMonic && obj.IsNormalized), 'MdeMat:Symbolic:Normalization', ...
                'Choose either monic or orthonormal polynomials; both are not generally compatible.');
            % Concrete definitions generate after their own parameters exist.
            % A derived leaf explicitly calls computeExpressions at its end.
        end
    end

    methods (Access = protected)
        function computeExpressions(obj)
            % COMPUTEEXPRESSIONS Generate polynomial basis function
            % expressions using recursion.

            x = obj.Variables(1);
            x = obj.transform(x);
            canonical = sym('mdematCanonicalCoordinate');
            while ismember(canonical,obj.Variables)
                canonical = sym([char(canonical),'_']);
            end

            polynomials = sym(zeros(obj.MaxDegree+1, 1));
            polynomials(1) = sym(1);
            for degree = 0:obj.MaxDegree-1
                [a, b, c] = obj.computeCoefficients(sym(degree));
                polynomials(degree+2) = expand((a*canonical+b)*polynomials(degree+1));
                if degree > 0
                    polynomials(degree+2) = expand(polynomials(degree+2)+c*polynomials(degree));
                end
            end
            expressions = sym(zeros(obj.MaxDegree+1, 1));
            for n = 0:obj.MaxDegree
                polynomial = polynomials(n+1);
                if obj.IsMonic
                    physical = expand(subs(polynomial, canonical, x));
                    leading = coeffs(physical, obj.Variables(1), 'All');
                    polynomial = polynomial/leading(1);
                elseif obj.IsNormalized
                    polynomial = obj.computeNormalizer(sym(n))*polynomial;
                end
                expressions(n+1) = subs(horner(simplify(polynomial)), canonical, x);
            end
            obj.Expressions = expressions;
        end

        function p = recursion(obj, x, n)
            % RECURSION Compute orthogonal polynomial using three-term
            % recurrence relation.
            %
            %   p = recursion(x, n) computes the nth orthogonal polynomial
            %   using the recurrence coefficients defined by subclasses.

            previous = sym(0); p = sym(1);
            for degree = 0:n-1
                [a, b, c] = obj.computeCoefficients(sym(degree));
                next = expand((a*x+b)*p+c*previous);
                previous = p; p = next;
            end
        end

    end

    methods (Abstract, Access = protected)
        % COMPUTECOEFFICIENTS Compute coefficients for three-term
        % recurrence relation.
        %
        %   [a, b, c] = computeCoefficients(n) returns the coefficients
        %   @a a, @a b, and @a c for the three-term recurrence relation
        %   at degree @a n. The recurrence relation is: P_{n+1}(x) =
        %   (a*x + b)*P_n(x) + c*P_{n-1}(x)
        [a, b, c] = computeCoefficients(obj, n)

        % COMPUTENORMALIZER Compute normalizer for orthonormal basis.
        %
        %   factor = computeNormalizer(n) returns the normalization @a
        %   factor for the nth polynomial to create orthonormal basis
        %   functions.
        normalizer = computeNormalizer(obj, n)

        % TRANSFORM Transform variable to polynomial's canonical domain.
        %
        %   x = transform(x) transforms @a x to the canonical domain
        %   for the specific polynomial family.
        x = transform(obj, x)
    end
end
