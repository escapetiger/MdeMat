classdef GaussHermiteRule < mdemat.common.integrate.OrthotopeRule
    % GAUSSHERMITERULE Gauss-Hermite numerical integration rule.
    %
    %   GaussHermiteRule implements numerical integration using the
    %   Gauss-Hermite method for integrands weighted by the Gaussian
    %   function. This method is optimal for integrating functions over
    %   the entire real line with the weight function:
    %
    %   \f[
    %     w(x) = \frac{e^{-x^2/2}}{\sqrt{2\pi}}
    %   \f]
    %
    %   For \f$n\f$ nodes, this method exactly integrates polynomials
    %   weighted by the Gaussian function up to degree \f$2n-1\f$. The
    %   nodes are the roots of the probabilist's Hermite polynomial
    %   \f$He_n(x)\f$ scaled for the weight \f$e^{-x^2/2}\f$.
    %
    %   This quadrature is particularly useful for probability integrals
    %   and Fourier transforms involving Gaussian functions.
    %
    % See also:
    %   mdemat.common.integrate.GaussLegendreRule,
    %   mdemat.common.integrate.GaussLobattoRule,
    %   mdemat.common.integrate.IntegrationRule

    methods (Access = protected)
        function bytes=workspaceBytes(~,counts)
            bytes=32*max(counts)^2;
        end
        function [x, w] = generate1d(~, np, options)
            % GENERATE1D Generate 1D Gauss-Hermite nodes and weights.
            %
            %   [x, w] = generate1d(obj, np) generates @a np Gauss-Hermite
            %   nodes @a x and corresponding weights @a w for the weight
            %   function e^{-x^2/2}/sqrt(2*pi) over the infinite domain.
            %
            %   [x, w] = generate1d(obj, np, lower=a, upper=b) generates
            %   nodes and weights, but ignores lower and upper bounds since
            %   Gauss-Hermite quadrature is defined over the infinite
            %   domain.

            arguments
                ~
                np(1, 1) {mustBePositive, mustBeInteger}
                options.lower(1, 1) {mustBeReal} = -inf %#ok<INUSA> Infinite-domain measure ignores finite interval bounds.
                options.upper(1, 1) {mustBeReal} = inf
            end

            data = mdemat.common.integrate.GaussHermiteRule.standardData(np);
            x = data.Nodes;
            w = data.ProbabilityWeights;
        end
    end
    methods
        function info = measureInfo(~)
            info = struct('Kind', 'standard-normal', 'Coordinates', 'cartesian', ...
                'CompositeSubdivision', false, 'Normalized', true);
        end
    end

    methods (Static)
        function data = standardData(count)
            %STANDARDDATA Standard-normal Gaussian rule with stable contractions.
            %   WeightedBasis(n+1,q)=sqrt(w_q)*He_n(z_q)/sqrt(n!).
            %   LogProbabilityWeights is authoritative when w_q underflows.
            %   No reciprocal Gaussian density is formed. The Christoffel
            %   identity w_q^{-1}=sum_{n=0}^{N-1} h_n(z_q)^2 supplies weights.
            arguments
                count (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
            end
            if count > sqrt(2^25/4)
                error('mdemat:quadrature:WorkspaceBudget', 'Gaussian rule workspace exceeds 256 MiB.');
            end
            if count == 1
                nodes = 0;
            else
                offDiagonal = sqrt(1:count-1);
                nodes = sort(eig(diag(offDiagonal, 1)+diag(offDiagonal, -1))).';
                nodes = (nodes-fliplr(nodes))/2;
            end
            values = mdemat.data.function.HermiteBasis.normalizedGaussianValues(count-1, nodes);
            columnNorm = vecnorm(values, 2, 1);
            if any(columnNorm == 0 | ~isfinite(columnNorm))
                error('mdemat:quadrature:HermiteRange', 'Hermite functions are not representable at this rule order.');
            end
            logWeights = -0.5*log(2*pi)-0.5*nodes.^2-2*log(columnNorm);
            shift = max(logWeights);
            logMass = shift+log(sum(exp(logWeights-shift)));
            logWeights = logWeights-logMass;
            weighted = (values./columnNorm)*exp(-0.5*logMass);
            data = struct('Nodes', nodes, 'ProbabilityWeights', exp(logWeights), ...
                'LogProbabilityWeights', logWeights, 'WeightedBasis', weighted, ...
                'Degrees', 0:count-1, 'Measure', 'standard-normal');
        end
    end

end
