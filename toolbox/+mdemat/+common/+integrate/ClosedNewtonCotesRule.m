classdef ClosedNewtonCotesRule < mdemat.common.integrate.OrthotopeRule
    % CLOSEDNEWTONCOTESRULE Closed Newton-Cotes numerical integration rule.
    %
    %   ClosedNewtonCotesRule implements numerical integration using the
    %   closed Newton-Cotes method, which includes the interval endpoints.
    %   This method creates equally spaced nodes and solves their Legendre
    %   moment equations. The local construction is limited to 32 nodes;
    %   high-order equispaced rules can be ill-conditioned and have signed
    %   weights. Prefer Gaussian rules when endpoints are not required.
    %
    %   The closed Newton-Cotes formula includes both endpoints of the
    %   integration interval. For \f$n\f$ nodes, the method has polynomial
    %   exactness of degree \f$n\f$ for odd \f$n\f$ and \f$n-1\f$ for even
    %   \f$n\f$. The nodes are equally distributed across the integration
    %   domain.
    %
    % See also:
    %   mdemat.common.integrate.GaussLegendreRule, 
    %   mdemat.common.integrate.GaussLobattoRule, 
    %   mdemat.common.integrate.MonteCarloOrthotopeRule

    methods (Access = protected)
        function [x, w] = generate1d(obj, np, options)
            % GENERATE1D Generate 1D closed Newton-Cotes nodes and weights.
            %
            %   [x, w] = generate1d(obj, np) generates @a np equally spaced
            %   nodes @a x and corresponding weights @a w for the interval
            %   \f$[0, 1]\f$.
            %
            %   [x, w] = generate1d(obj, np, lower=a, upper=b) generates
            %   nodes and weights for the interval \f$[a, b]\f$.

            arguments
                obj
                np(1, 1) {mustBePositive, mustBeInteger}
                options.lower(1, 1) {mustBeReal} = 0
                options.upper(1, 1) {mustBeReal} = 1
            end

            a = options.lower;
            b = options.upper;

            assert(all(a <= b, 'all'), 'mdemat:common:quadrature:ClosedNewtonCotesRule:InvalidInput', ...
                '%s', 'a <= b is required.');

            if a == b
                [x, w] = deal(a, 0);
                return;
            end

            if np == 1
                x = a/2+b/2;
                w = b - a;
                return;
            end

            if np > 32
                error('mdemat:quadrature:NewtonCotesOrder', ...
                    'Closed Newton-Cotes construction supports at most 32 nodes per axis.');
            end
            x = linspace(0, 1, np);
            % Integral_0^1 P_k(2*x-1) dx is one for k=0, zero otherwise.
            % Avoid monomial cardinal products and their cancelling integral
            % coefficients; this tiny solve is separate from basis objects.
            coordinates = 2*x-1;
            moments = zeros(np,np);
            moments(1,:) = 1; moments(2,:) = coordinates;
            for degree = 1:np-2
                moments(degree+2,:) = ((2*degree+1)*coordinates.*moments(degree+1,:) ...
                    -degree*moments(degree,:))/(degree+1);
            end
            target = zeros(np,1); target(1) = 1;
            w = (moments\target).';

            [x, w] = obj.mapInterval(x, w, a, b);
        end
    end
end
