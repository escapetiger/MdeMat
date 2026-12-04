classdef MonteCarloSphereRule < mdemat.common.integrate.SphereRule
    % MONTECARLOSPHERERULE Monte Carlo integration rule on sphere.
    %
    %   MonteCarloSphereRule implements Monte Carlo integration over
    %   spheres of arbitrary dimension using the normalized Gaussian
    %   method for uniform point generation. This method is particularly
    %   useful for high-dimensional integration problems and integrands
    %   with discontinuities or singularities.
    %
    %   The implementation uses the normalized Gaussian method:
    %   multivariate normal random vectors are generated and normalized to
    %   unit length, ensuring uniform distribution on the sphere
    %   surface.
    %
    % See also:
    %   mdemat.common.integrate.MonteCarloOrthotopeRule,
    %   mdemat.common.integrate.LebedevRule,
    %   mdemat.common.integrate.GaussTrapezoidalRule

    properties (SetAccess = private)
        Seed % Random number generator seed for reproducibility
    end

    methods
        function obj = MonteCarloSphereRule(nDims, options)
            % MONTECARLOSPHERERULE Constructor for
            % MonteCarloSphereRule.
            %
            %   obj = MonteCarloSphereRule(nDims) creates a Monte Carlo
            %   rule that supports up to @a nDims dimensions with default
            %   random seed.
            %
            %   obj = MonteCarloSphereRule(nDims, seed=seed) creates a
            %   Monte Carlo rule with the specified random number generator
            %   seed @a seed.

            arguments
                nDims {mustBePositive, mustBeInteger}
                options.seed = []
                options.coord {mustBeMember(options.coord, ["car", "stdsph", "cossph"])} = "car"
            end

            obj@mdemat.common.integrate.SphereRule(nDims, coord=options.coord);
            if ~isempty(options.seed)
                validateattributes(options.seed, {'numeric'}, ...
                    {'real', 'finite', 'scalar', 'integer', '>=', 0, '<=', 4294967295});
            end
            obj.Seed = options.seed;
        end
    end

    methods (Access = protected)
        function parameters=configurationParameters(obj)
            parameters=configurationParameters@mdemat.common.integrate.SphereRule(obj);
            parameters.Seed=obj.Seed;
        end
        function values=sampleNormal(~,stream,count,dimensions)
            if isempty(stream),values=randn(count,dimensions);
            else,values=randn(stream,count,dimensions);end
        end
        function [X, w] = generateImpl(obj, geometry, np)
            % GENERATEIMPL Generate uniformly distributed nodes and
            % weights.
            %
            %   [X, w] = generateImpl(obj, geometry, np) generates
            %   @a np uniformly distributed points @a X and corresponding
            %   weights @a w on the sphere @a geometry.

            arguments
                obj mdemat.common.integrate.MonteCarloSphereRule
                geometry mdemat.data.geometry.Sphere
                np(1, 1) {mustBePositive, mustBeInteger}
            end

            c = geometry.Center;
            r = geometry.Radius;
            nd = geometry.NDims;
            coord = obj.Coord;
            seed = obj.Seed;

            stream=[];if ~isempty(seed),stream=RandStream('mt19937ar','Seed',double(seed));end
            X=obj.sampleNormal(stream,np,nd);
            if ~isnumeric(X)||~isequal(size(X),[np,nd])||any(~isfinite(X),'all')
                error('mdemat:quadrature:RandomDirection','Direction samples require finite point-by-dimension values.');
            end
            if any(vecnorm(X, 2, 2) == 0)
                error('mdemat:quadrature:RandomDirection', 'A zero Gaussian direction cannot be normalized.');
            end
            X = (X ./ vecnorm(X, 2, 2)).';
            X = X * r + c(:);
            w = ones(1, np) / np;
            w = w*geometry.magnitude();

            if ismember(coord, ["stdsph", "cossph"])
                X = geometry.cartesianToSpherical(X);
            end

            if strcmpi(coord, "cossph")
                zenith = 1:nd-2;
                X(zenith, :) = -cos(X(zenith, :));
            end

        end
    end
end
