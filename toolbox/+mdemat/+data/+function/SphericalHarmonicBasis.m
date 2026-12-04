classdef SphericalHarmonicBasis < mdemat.data.function.Function
    % SPHERICALHARMONICBASIS Spherical harmonic orthogonal basis functions.
    %
    %   SphericalHarmonicBasis generates spherical harmonic basis functions
    %   up to a specified maximum degree. The basis functions are
    %   orthogonal on the unit sphere with respect to the standard
    %   spherical measure.
    %   Modes are ordered by degree, then [m=0, cos(phi), sin(phi), ...].
    %   The real convention cancels the Condon--Shortley phase, so changing
    %   isNormalized changes only the scale of each mode.
    %
    % See also:
    %   mdemat.data.function.Function, mdemat.data.function.FourierBasis

    properties (SetAccess = private)
        MaxDegree % Maximum degree l
        IsNormalized % Flag for orthonormal basis functions
    end

    properties (Dependent)
        ModeLabels % Mathematical mode labels, one row per stored component
        ModeDegrees % Nonnegative degree/frequency for each stored component
    end

    methods
        function obj = SphericalHarmonicBasis(maxDegree, options)
            % SPHERICALHARMONICBASIS Construct spherical harmonic basis
            % functions.
            %
            %   obj = SphericalHarmonicBasis(maxDegree) creates
            %   spherical harmonic basis functions up to @a maxDegree.
            %
            %   obj = SphericalHarmonicBasis(maxDegree, isNormalized=true)
            %   creates orthonormal spherical harmonic basis functions.

            arguments
                maxDegree(1, 1) {mustBeFinite, mustBeNonnegative, mustBeInteger}
                options.isNormalized(1, 1) logical = false
            end

            obj = obj@mdemat.data.function.Function(nDims = 2, nCodims = (maxDegree + 1)^2);
            obj.MaxDegree = maxDegree;
            obj.IsNormalized = options.isNormalized;
        end
    end

    methods
        function labels = get.ModeLabels(obj)
            position = (0:obj.NCodims-1).';
            degree = floor(sqrt(position));
            offset = position-degree.^2;
            azimuth = ceil(offset/2);
            azimuth(mod(offset, 2) == 0) = -azimuth(mod(offset, 2) == 0);
            labels = [degree, azimuth];
        end
        function degrees = get.ModeDegrees(obj)
            labels = obj.ModeLabels;
            degrees = labels(:, 1);
        end
        function info = modeInfo(obj)
            %MODEINFO Labels (l,+m)/(l,-m) select real cosine/sine harmonics.
            context = obj.mathematicalContext();
            info = struct('Family', 'real-spherical-harmonic', ...
                'Labels', obj.ModeLabels, 'Degrees', obj.ModeDegrees, ...
                'IsNormalized', context.IsNormalized, ...
                'Coordinates', context.Coordinates, 'Domain', context.Domain, ...
                'Weight', context.Weight, 'MathematicsDeclared', context.MathematicsDeclared);
        end
    end

    methods (Access = protected)
        function context = mathematicalContext(obj)
            context = struct('Coordinates', 'unspecified', 'Domain', [], ...
                'Weight', 'unspecified', 'IsNormalized', [], 'MathematicsDeclared', false);
            if strcmp(class(obj), 'mdemat.data.function.SphericalHarmonicBasis')
                context.Coordinates = 'mu=cos(theta),phi'; context.Domain = [-1, 1; 0, 2*pi];
                context.Weight = 'surface dmu dphi'; context.IsNormalized = logical(obj.IsNormalized);
                context.MathematicsDeclared = true;
            end
        end

        function Y = evalImpl(obj, X)
            % EVALIMPL Implementation of function evaluation.

            assert(isreal(X) && all(isfinite(X(:))) && all(abs(X(1, :)) <= 1), ...
                'MdeMat:SphericalHarmonic:InvalidCoordinates', ...
                'Use finite real (mu,phi) coordinates with -1<=mu<=1.');
            np = size(X, 2);
            Y  = zeros(obj.NCodims, np);
        
            mu  = X(1, :);
            phi = X(2, :);
        
            idx = 1;
            for l = 0:obj.MaxDegree
                %< MATLAB legendre returns P_l^m(mu), m=0..l, with Condon–Shortley phase included.
                if obj.IsNormalized
                    % MATLAB norm cancels the Condon--Shortley phase and
                    % includes sqrt((2l+1)/2*(l-m)!/(l+m)!).
                    P = legendre(l, mu, 'norm')/sqrt(2*pi);
                else
                    P = legendre(l, mu);
                end
                %                  %< size: (l+1) x np, rows m=0..l
                P = P([1, repelem(2:l+1, 2)], :);     %< size: (2*l+1) x np, order [0,1,1,2,2,...]
        
                %< Trig part for real basis: [1, cos(phi), sin(phi), cos(2phi), sin(2phi), ...]
                T = zeros(2*l+1, np);
                T(1, :) = 1;
                if l >= 1
                    mvec = (1:l).';
                    T(2:2:end, :) = cos(mvec * phi);
                    T(3:2:end, :) = sin(mvec * phi);
                end
        
                m_abs = [0, repelem(1:l, 2)].';
                % Cancel the phase included by MATLAB's legendre for both
                % normalized and unnormalized real harmonics.
                if obj.IsNormalized
                    Z = P.*T;
                else
                    Z = (-1).^m_abs.*P.*T;
                end
        
                if obj.IsNormalized
                    %< Real orthonormal spherical harmonics:
                    %<   m=0:        N_{l0} P_l^0
                    %<   m=+k:  (-1)^k sqrt(2) N_{lk} P_l^k cos(k phi)
                    %<   m=-k:  (-1)^k sqrt(2) N_{lk} P_l^k sin(k phi), k>=1
                    %<
                    %< N_{lm} = sqrt((2l+1)/(4pi) * (l-m)!/(l+m)!)
                    %<
                    %< Use gammaln for stability (avoids factorial overflow).
                    S = ones(2*l+1, 1);
                    if l >= 1, S(2:end) = sqrt(2); end
                    Z = Z.*S;
                end
        
                Y(idx:idx+2*l, :) = Z;
                idx = idx + 2*l + 1;
            end
        end
    end
end
