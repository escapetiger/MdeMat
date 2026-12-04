classdef CardinalKernelBasis < mdemat.data.function.Function
    %CARDINALKERNELBASIS Positive distance-normalized cardinal kernel basis.
    %   For distinct nodes c_i, weights a_i=prod_(j~=i) 1/|c_i-c_j| define
    %   phi_i(x)=(a_i/|x-c_i|)/sum_j(a_j/|x-c_j|), with phi_i(c_j)=delta_ij.
    %   This is a partition-of-unity kernel, not polynomial Lagrange
    %   interpolation. Duplicate nodes are rejected, never silently removed.
    %   Derivatives are not supplied. Construct a new basis to change nodes.
    properties (SetAccess = private)
        Nodes
        Weights % Convenience weights; tiny entries may underflow to zero
        LogWeights % Authoritative scale-invariant logarithmic identity
    end
    methods
        function obj = CardinalKernelBasis(nodes)
            arguments
                nodes {mustBeNumeric, mustBeFloat, mustBeReal, mustBeFinite, mustBeNonempty}
            end
            assert(ismatrix(nodes) && size(nodes, 1) > 0, ...
                'MdeMat:CardinalKernel:InvalidNodes', 'Nodes must be a nonempty d-by-n matrix.');
            assert(size(unique(nodes.', 'rows'), 1) == size(nodes, 2), ...
                'MdeMat:CardinalKernel:DuplicateNodes', 'Cardinal nodes must be distinct.');
            obj@mdemat.data.function.Function(nDims=size(nodes, 1), nCodims=size(nodes, 2));
            obj.Nodes = nodes;
            logarithms = obj.logDistances(nodes);
            logarithms(1:obj.NCodims+1:end) = 0;
            assert(all(isfinite(logarithms(:))), ...
                'MdeMat:CardinalKernel:UnresolvedDistance', ...
                'Inter-node distances must be finite and resolvable.');
            obj.LogWeights = -sum(logarithms, 2);
            obj.LogWeights = obj.LogWeights-max(obj.LogWeights);
            obj.Weights = exp(obj.LogWeights);
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            assert(isreal(points) && all(isfinite(points(:))), ...
                'MdeMat:CardinalKernel:InvalidPoints', 'Kernel points must be finite and real.');
            logarithms = obj.logDistances(points);
            values = zeros(obj.NCodims, size(points, 2));
            matches = logarithms == -Inf;
            coincident = any(matches, 1);
            values(:, coincident) = double(matches(:, coincident));
            other = ~coincident;
            if any(other)
                logs = obj.LogWeights-logarithms(:, other);
                logs = logs-max(logs, [], 1);
                numerators = exp(logs);
                values(:, other) = numerators./sum(numerators, 1);
            end
        end
    end
    methods (Access = private)
        function logarithms = logDistances(obj, points)
            % Log hypot avoids both overflowing finite differences and
            % losing subnormal separations when coordinate scales differ.
            logarithms = -Inf(obj.NCodims, size(points, 2));
            for axis = 1:obj.NDims
                left = obj.Nodes(axis, :).';
                right = points(axis, :);
                difference = left-right;
                current = log(abs(difference));
                overflow = isinf(difference);
                if any(overflow, 'all')
                    scale = max(abs(left), abs(right));
                    scaled = log(scale)+log(abs(left./scale-right./scale));
                    current(overflow) = scaled(overflow);
                end
                largest = max(logarithms, current);
                present = isfinite(largest);
                combined = largest;
                combined(present) = largest(present)+0.5*log( ...
                    exp(2*(logarithms(present)-largest(present)))+ ...
                    exp(2*(current(present)-largest(present))));
                logarithms = combined;
            end
        end
    end
end
