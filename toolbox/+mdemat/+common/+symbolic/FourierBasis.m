classdef FourierBasis < mdemat.data.function.SymbolicFunction
    % FOURIERBASIS Fourier orthogonal basis functions.
    %
    %   FourierBasis generates trigonometric Fourier basis functions up to
    %   a specified maximum degree. The basis functions include constant,
    %   sine, and cosine terms, orthogonal on the interval \f$[0, 2\pi]\f$.
    %
    % See also:
    %   mdemat.data.function.SymbolicFunction,
    %   mdemat.common.symbolic.SphericalHarmonicBasis

    properties (SetAccess = protected)
        MaxDegree % Maximum degree
        IsNormalized % Flag for orthonormal basis functions
        Lower % Lower bound
        Upper % Upper bound
    end

    methods
        function obj = FourierBasis(variables, maxDegree, options)
            % FOURIERBASIS Construct Fourier basis functions.
            %
            %   obj = FourierBasis(variables, maxDegree) creates Fourier
            %   basis functions using the specified @a variables up to @a
            %   maxDegree.
            %
            %   obj = FourierBasis(variables, maxDegree, isNormalized=true)
            %   creates orthonormal Fourier basis functions.

            arguments
                variables {mustBeA(variables, 'sym')}
                maxDegree (1, 1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized (1, 1) logical = false
                options.maxModes (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 10001
                options.lower (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = 0
                options.upper (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite} = 2 * pi
            end

            assert(isscalar(variables), 'mdemat:symbolic:Variables', 'This basis requires exactly one symbolic variable.');
            obj = obj@mdemat.data.function.SymbolicFunction(variables);
            assert(2*maxDegree+1 <= options.maxModes, 'mdemat:symbolic:GenerationBudget', ...
                'Symbolic generation exceeds maxModes; raise the explicit budget if intended.');
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
            assert(options.upper > options.lower, 'MdeMat:Symbolic:Interval', 'Fourier interval bounds must be strictly ordered.');
            obj.Lower = options.lower;
            obj.Upper = options.upper;
            % A derived constructor generates after its own parameters exist.
            if strcmp(class(obj),'mdemat.common.symbolic.FourierBasis')
                obj.computeExpressions();
            end
        end
    end

    methods (Access = protected)
        function computeExpressions(obj)
            % COMPUTEEXPRESSIONS Compute Fourier basis function
            % expressions.

            expressions = sym(zeros(2*obj.MaxDegree+1,1));
            L = sym(obj.Upper)-sym(obj.Lower);
            x = obj.Variables(1);
            x = 2 * sym(pi) * (x - obj.Lower) / L;

            if obj.IsNormalized
                expressions(1) = sqrt(2*sym(pi)) / sqrt(2*sym(pi)*L);
            else
                expressions(1) = sym(1);
            end

            for k = 1:obj.MaxDegree

                if obj.IsNormalized
                    normalizer = sqrt(2*sym(pi)) / sqrt(sym(pi)*L);
                else
                    normalizer = sym(1);
                end

                expressions(2*k) = normalizer * cos(k*x);
                expressions(2*k+1) = normalizer * sin(k*x);
            end
            obj.Expressions = expressions;
        end
    end
end
