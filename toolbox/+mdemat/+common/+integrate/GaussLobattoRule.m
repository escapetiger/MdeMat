classdef GaussLobattoRule < mdemat.common.integrate.OrthotopeRule
    % GAUSSLOBATTORULE Gauss-Lobatto numerical integration rule.
    %
    %   GaussLobattoRule implements numerical integration using the
    %   Gauss-Lobatto method, which includes both interval endpoints.
    %   This method provides high accuracy while constraining the nodes
    %   to include the boundary points.
    %
    %   The Gauss-Lobatto quadrature formula includes both endpoints of the
    %   integration interval. For \f$n\f$ nodes, the method has polynomial
    %   exactness of degree \f$2n-3\f$.
    %   The one-node extension uses the midpoint with weight b-a.
    %
    % See also:
    %   mdemat.common.integrate.GaussLegendreRule,
    %   mdemat.common.integrate.ClosedNewtonCotesRule,
    %   mdemat.common.integrate.MonteCarloOrthotopeRule

    methods (Access = protected)
        function bytes=workspaceBytes(~,counts)
            bytes=128*max(counts);
        end
        function [x, w] = generate1d(obj, np, options)
            % GENERATE1D Generate 1D Gauss-Lobatto nodes and weights.
            %
            %   [x, w] = generate1d(obj, np) generates @a np Gauss-Lobatto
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

            assert(all(a <= b, 'all'), 'mdemat:common:quadrature:GaussLobattoRule:InvalidInput', ...
                '%s', 'a <= b is required.');

            if np == 1
                x = a/2+b/2;
                w = b - a;
                return;
            end

            if a == b
                [x, w] = deal(a, 0);
                return;
            end

            x = cos(pi * ((np - 1):-1:0) / (np - 1));

            converged = false;
            for iteration = 1:100
                x0 = x;
                [terminal, previous] = terminalLegendre(x,np-1);
                update = (x.*terminal-previous)./(np*terminal);
                x = x0-update;
                if all(isfinite(x)) && max(abs(update)) <= 8*eps(max(1, max(abs(x))))
                    converged = true;
                    break;
                end
            end
            if ~converged
                error('mdemat:quadrature:LobattoConvergence', 'Lobatto iteration exhausted its finite budget.');
            end
            % The weights belong to the accepted nodes, not the last
            % pre-update recurrence. Only two adjacent polynomial vectors
            % are needed, rather than a full degree-by-node table.
            terminal = terminalLegendre(x,np-1);
            x = (x+1)/2;
            w = 1 ./ ((np - 1) * np * terminal.^2);
            [x, w] = obj.mapInterval(x, w, a, b);
        end
    end
end

function [current,previous] = terminalLegendre(points,degree)
previous = ones(size(points));
current = points;
for index = 1:degree-1
    next = ((2*index+1)*points.*current-index*previous)/(index+1);
    previous = current;
    current = next;
end
end
