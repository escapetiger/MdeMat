classdef SeparableGraph
    % SEPARABLEGRAPH Cartesian product of ordered embedded factor graphs.
    %   Stores numeric axis vertices/edges directly. Product edge identity
    %   includes the selected factor axis, factor edge, and other vertices;
    %   loops/parallel edges remain distinct. This is not a tensor low rank.
    properties (SetAccess = private)
        Vertices
        Edges
    end
    properties (Dependent)
        NDims
        NVertices
        NEdges
        NTotalVertices
        NTotalEdges
    end
    methods

        function obj = SeparableGraph(vertices, edges)
            assert(iscell(vertices) && isvector(vertices) && ~isempty(vertices) && ...
                   iscell(edges) && isvector(edges) && numel(vertices) == numel(edges), ...
                   'mdemat:data:mesh:SeparableGraph:DimensionMismatch', 'Require matching nonempty factor cells.');
            vertices = vertices(:).';
            edges = edges(:).';
            for k = 1:numel(vertices)
                assert(isnumeric(vertices{k}) && isreal(vertices{k}) && ...
                       (isvector(vertices{k}) || isempty(vertices{k})) && all(isfinite(vertices{k})), ...
                       'mdemat:data:mesh:SeparableGraph:InvalidVertices', 'Each factor stores finite real scalar coordinates.');
                e = edges{k};
                assert(isnumeric(e) && isreal(e) && ismatrix(e) && size(e, 2) == 2, ...
                       'mdemat:data:mesh:SeparableGraph:InvalidEdges', 'Factor edges require two endpoint columns.');
                assert(all(isfinite(e), 'all') && all(e == fix(e), 'all') && ...
                       all(e >= 1 & e <= numel(vertices{k}), 'all'), ...
                       'mdemat:data:mesh:SeparableGraph:InvalidEdgeIndices', 'Invalid factor endpoint IDs.');
                vertices{k} = vertices{k}(:);
                edges{k} = e;
            end
            obj.Vertices = vertices;
            obj.Edges = edges;
            assert(obj.NTotalVertices <= flintmax && obj.NTotalEdges <= flintmax, ...
                   'mdemat:data:mesh:SeparableGraph:Capacity', 'Product IDs exceed exact integer range.');
        end

        function n = get.NDims(obj)
            n = numel(obj.Vertices);
        end

        function n = get.NVertices(obj)
            n = cellfun(@numel, obj.Vertices);
        end

        function n = get.NEdges(obj)
            n = cellfun(@(x) size(x, 1), obj.Edges);
        end

        function n = get.NTotalVertices(obj)
            n = prod(obj.NVertices);
        end

        function n = get.NTotalEdges(obj)
            counts = obj.NVertices;
            edges = obj.NEdges;
            n = 0;
            for k = 1:obj.NDims
                n = n + edges(k) * prod(counts([1:k - 1, k + 1:end]));
            end
        end

        function graph = full(obj, options)
            % FULL Explicit expansion with allocation budgets and F ordering.
            arguments
                obj mdemat.data.mesh.SeparableGraph
                options.maxVertices (1, 1) double {mustBeNonnegative, mustBeFinite} = 1e6
                options.maxEdges (1, 1) double {mustBeNonnegative, mustBeFinite} = 2e6
                options.maxBytes (1, 1) double {mustBePositive, mustBeFinite} = 512 * 2^20
            end
            nv = obj.NTotalVertices;
            ne = obj.NTotalEdges;
            d = obj.NDims;
            assert(nv <= options.maxVertices && ne <= options.maxEdges && ...
                   8 * (nv * d + 2 * ne) <= options.maxBytes, ...
                   'mdemat:data:mesh:SeparableGraph:ExpansionBudget', 'Explicit graph exceeds its allocation budget.');
            if nv == 0
                graph = mdemat.data.mesh.Graph(zeros(0, d), zeros(0, 2));
                return
            end
            counts = obj.NVertices;
            strides = [1, cumprod(counts(1:end - 1))];
            % Allocate the product once, not d complete NDGRID arrays plus
            % their concatenation. Concatenated scalar representatives retain
            % the original mixed numeric-class promotion of CELL2MAT.
            prototype = cellfun(@(v) v(1), obj.Vertices, 'UniformOutput', false);
            prototype = [prototype{:}];
            vertices = zeros(nv, d, 'like', prototype);
            for k = 1:d
                column = repelem(obj.Vertices{k}, strides(k));
                vertices(:, k) = repmat(column, nv/numel(column), 1);
            end
            edges = zeros(ne, 2);
            offset = 0;
            for k = 1:d
                factor = double(obj.Edges{k});
                if isempty(factor), continue; end
                others = [1:k - 1, k + 1:d];
                % Expand the remaining factors directly in F order. Only
                % one column is live, rather than an nOther-by-(d-1) index
                % table. Product edge identity stays axis/edge/other-vertex.
                base = 1;
                for axis = others
                    shifted = base + (0:counts(axis)-1)*strides(axis);
                    base = shifted(:);
                end
                % Endpoint IDs are exact doubles even if factors use a
                % small integer class; global IDs must never saturate.
                for e = 1:size(factor, 1)
                    rows = offset + (1:numel(base));
                    edges(rows, :) = base + (factor(e, :) - 1) * strides(k);
                    offset = offset + numel(base);
                end
            end
            graph = mdemat.data.mesh.Graph(vertices, edges);
        end

    end
end
