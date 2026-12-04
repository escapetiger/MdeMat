classdef Graph
    % GRAPH Embedded graph with ordered vertex and edge identities.
    %   Vertices are nv-by-d and Edges are ne-by-2 endpoint indices.
    %   Duplicate edge rows and self-loops are valid; no implicit sorting
    %   occurs. Display is undirected; endpoint order is not a flux sign.
    properties (SetAccess = private)
        Vertices
        Edges
    end
    properties (Dependent)
        NDims
        NVertices
        NEdges
    end
    methods

        function obj = Graph(vertices, edges)
            if nargin < 1
                vertices = zeros(0, 0);
            end
            if nargin < 2
                edges = zeros(0, 2);
            end
            assert(isnumeric(vertices) && isreal(vertices) && ismatrix(vertices) && ...
                   all(isfinite(vertices), 'all'), ...
                   'mdemat:data:mesh:Graph:InvalidVertices', 'Vertices require finite real numeric rows.');
            assert(isnumeric(edges) && isreal(edges) && ismatrix(edges) && ...
                   (size(edges, 2) == 2 || isempty(edges)), ...
                   'mdemat:data:mesh:Graph:InvalidEdges', 'Edges require two endpoint columns.');
            assert(all(isfinite(edges), 'all') && all(edges == fix(edges), 'all') && ...
                   all(edges >= 1 & edges <= size(vertices, 1), 'all'), ...
                   'mdemat:data:mesh:Graph:InvalidEdgeIndices', 'Edges must reference valid vertex IDs.');
            obj.Vertices = vertices;
            obj.Edges = reshape(edges, [], 2);
        end

        function n = get.NDims(obj)
            n = size(obj.Vertices, 2);
        end

        function n = get.NVertices(obj)
            n = size(obj.Vertices, 1);
        end

        function n = get.NEdges(obj)
            n = size(obj.Edges, 1);
        end

    end
end
