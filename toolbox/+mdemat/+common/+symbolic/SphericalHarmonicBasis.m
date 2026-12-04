classdef SphericalHarmonicBasis < mdemat.data.function.SymbolicFunction
    % SPHERICALHARMONICBASIS Spherical harmonic orthogonal basis functions.
    %
    %   SphericalHarmonicBasis generates spherical harmonic basis functions
    %   up to a specified maximum degree. The basis functions are
    %   orthogonal on the unit sphere with respect to the standard
    %   spherical measure.
    %   Modes are ordered by degree, then [m=0, cos(phi), sin(phi), ...].
    %   The real convention cancels the Condon--Shortley phase. For m>0,
    %   the orthonormal factor is sqrt(2)*N_lm, where
    %   N_lm = sqrt((2*l+1)/(4*pi)*(l-m)!/(l+m)!).
    %
    % See also:
    %   mdemat.data.function.SymbolicFunction, mdemat.common.symbolic.FourierBasis

    properties (SetAccess = protected)
        MaxDegree % Maximum degree l
        IsNormalized % Flag for orthonormal basis functions
    end

    methods
        function obj = SphericalHarmonicBasis(variables, maxDegree, options)
            % SPHERICALHARMONICBASIS Construct spherical harmonic basis
            % functions.
            %
            %   obj = SphericalHarmonicBasis(variables, maxDegree) creates
            %   spherical harmonic basis functions using the specified
            %   @a variables (mu, phi) up to @a maxDegree.
            %
            %   obj = SphericalHarmonicBasis(variables, maxDegree,
            %   isNormalized=true) creates orthonormal spherical harmonic
            %   basis functions.

            arguments
                variables {mustBeA(variables, 'sym'), mustBeNonempty}
                maxDegree (1, 1) double {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized (1, 1) logical = false
                options.maxModes (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger} = 4096
            end

            assert(all(numel(variables) == 2, 'all'), 'mdemat:common:symbolic:SphericalHarmonicBasis:InvalidInput', ...
                '%s', 'Spherical harmonics require the variables [mu; phi].');
            obj = obj@mdemat.data.function.SymbolicFunction(variables);
            assert((maxDegree+1)^2 <= options.maxModes, 'mdemat:symbolic:GenerationBudget', ...
                'Symbolic generation exceeds maxModes; raise the explicit budget if intended.');
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
            % A derived constructor generates after its own parameters exist.
            if strcmp(class(obj),'mdemat.common.symbolic.SphericalHarmonicBasis')
                obj.computeExpressions();
            end
        end
    end

    methods (Access = protected)
        function computeExpressions(obj)
            mu = obj.Variables(1); phi = obj.Variables(2);
            polynomials = sym(zeros(obj.MaxDegree+1, 1));
            polynomials(1) = sym(1);
            previous = sym(0);
            for degree = 0:obj.MaxDegree-1
                current = polynomials(degree+1);
                polynomials(degree+2) = expand(((2*degree+1)*mu*current-degree*previous)/sym(degree+1));
                previous = current;
            end
            expressions = sym(zeros((obj.MaxDegree+1)^2, 1));
            index = 1;
            for degree = 0:obj.MaxDegree
                polynomial = polynomials(degree+1);
                normalizer = sym(1);
                if obj.IsNormalized, normalizer = sqrt((2*degree+1)/(4*sym(pi))); end
                expressions(index) = normalizer*polynomial;
                index = index+1;
                for azimuth = 1:degree
                    % Positive associated function: Condon--Shortley phases
                    % cancel in this project's real cosine/sine convention.
                    associated = (1-mu^2)^(sym(azimuth)/2)*diff(polynomial, mu, azimuth);
                    normalizer = sym(1);
                    if obj.IsNormalized
                        normalizer = sqrt((2*degree+1)/(2*sym(pi))* ...
                            factorial(sym(degree-azimuth))/factorial(sym(degree+azimuth)));
                    end
                    expressions(index) = simplify(normalizer*associated*cos(azimuth*phi));
                    expressions(index+1) = simplify(normalizer*associated*sin(azimuth*phi));
                    index = index+2;
                end
            end
            obj.Expressions = expressions;
        end
    end
end
