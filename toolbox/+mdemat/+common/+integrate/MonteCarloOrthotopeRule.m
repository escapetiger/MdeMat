classdef MonteCarloOrthotopeRule < mdemat.common.integrate.OrthotopeRule
    % MONTECARLOORTHOTOPERULE Monte Carlo numerical integration rule.
    %
    %   MonteCarloOrthotopeRule implements Monte Carlo integration methods using
    %   random sampling for numerical quadrature. This class manages
    %   random number generation with reproducible seeding and provides
    %   uniform random sampling over orthotope domains.
    %
    %   Monte Carlo methods approximate integrals by random sampling and
    %   averaging function values. The convergence rate is typically
    %   O(1/sqrt(n)) for IID averages with finite variance. This retained
    %   rule forms a tensor product of independent axis samples; prod(np)
    %   output points are not prod(np) independent joint draws.
    %
    % See also:
    %   GaussLegendreRule, GaussLobattoRule, MonteCarloSphereRule

    properties (SetAccess = private)
        Seed % Random number generator seed for reproducibility
    end

    methods
        function obj = MonteCarloOrthotopeRule(nDims, options)
            % MONTECARLOORTHOTOPERULE Constructor for MonteCarloOrthotopeRule.
            %
            %   obj = MonteCarloOrthotopeRule(nDims) creates a Monte Carlo rule that
            %   supports up to @a nDims dimensions with default random
            %   seed.
            %
            %   obj = MonteCarloOrthotopeRule(nDims, seed=seed) creates a Monte Carlo
            %   rule with the specified random number generator seed @a seed.

            arguments
                nDims {mustBePositive, mustBeInteger}
                options.seed = []
            end

            obj@mdemat.common.integrate.OrthotopeRule(nDims);
            if ~isempty(options.seed)
                validateattributes(options.seed, {'numeric'}, ...
                    {'real', 'finite', 'scalar', 'integer', '>=', 0, '<=', 4294967295});
            end
            obj.Seed = options.seed;
        end
    end

    methods (Access = protected)
        function parameters=configurationParameters(obj)
            parameters=struct('Seed',obj.Seed);
        end
        function unit=sampleUnitAxis(~,stream,count)
            if isempty(stream),unit=rand(1,count);else,unit=rand(stream,1,count);end
        end
        function [nodes, weights] = generateImpl(obj, geometry, counts)
            % One stream per complete tensor generation. Factors use
            % independent draws, not repetitions of a reset seed.
            nd = geometry.NDims;
            if isscalar(counts), counts = repmat(counts, 1, nd); end
            if numel(counts) ~= nd
                error('mdemat:common:quadrature:OrthotopeRule:InvalidInput', 'One count per axis is required.');
            end
            stream = [];
            if ~isempty(obj.Seed), stream = RandStream('mt19937ar', 'Seed', double(obj.Seed)); end
            nodes = cell(1, nd); weights = cell(1, nd);
            for axis = 1:nd
                unit=obj.sampleUnitAxis(stream,counts(axis));
                [nodes{axis}, weights{axis}] = obj.mapInterval(unit, ...
                    ones(1, counts(axis))/counts(axis), geometry.Lower(axis), geometry.Upper(axis));
            end
            [nodes{:}] = ndgrid(nodes{:});
            [weights{:}] = ndgrid(weights{:});
            nodes = reshape(cat(nd+1, nodes{:}), [], nd).';
            weights = reshape(prod(cat(nd+1, weights{:}), nd+1), 1, []);
        end
        function [nodes, weights] = generate1d(obj, count, options)
            arguments
                obj
                count (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
                options.lower (1, 1) double {mustBeFinite, mustBeReal} = 0
                options.upper (1, 1) double {mustBeFinite, mustBeReal} = 1
            end
            stream = [];
            if ~isempty(obj.Seed), stream = RandStream('mt19937ar', 'Seed', double(obj.Seed)); end
            unit=obj.sampleUnitAxis(stream,count);
            [nodes, weights] = obj.mapInterval(unit, ones(1, count)/count, options.lower, options.upper);
        end
    end
end
