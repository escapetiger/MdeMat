classdef TestGraph < matlab.unittest.TestCase
    methods (Test)

        function emptyGraphHasExplicitEmptyConnectivity(test)
            graph = mdemat.data.mesh.Graph();
            test.verifyEmpty(graph.Vertices);
            test.verifySize(graph.Edges, [0, 2]);
            test.verifyEqual([graph.NDims, graph.NVertices, graph.NEdges], [0, 0, 0]);
        end

        function valueConstructionPreservesOrderedIdentity(test)
            for d = 1:3
                vertices = [zeros(1, d); ones(1, d); 2 * ones(1, d)];
                edges = [2, 3; 1, 1; 1, 2; 1, 2];
                graph = mdemat.data.mesh.Graph(vertices, edges);
                copy = graph;
                test.verifyEqual(graph.Vertices, vertices);
                test.verifyEqual(copy.Edges, edges);
                test.verifyEqual([graph.NDims, graph.NVertices, graph.NEdges], [d, 3, 4]);
                replacement = mdemat.data.mesh.Graph(3 * vertices, edges);
                test.verifyEqual(copy.Vertices, vertices);
                test.verifyEqual(replacement.Vertices, 3 * vertices);
            end
        end

        function constructionRejectsInvalidCoordinatesAndEndpoints(test)
            test.verifyError(@() mdemat.data.mesh.Graph('bad', []), 'mdemat:data:mesh:Graph:InvalidVertices');
            test.verifyError(@() mdemat.data.mesh.Graph([0; NaN], []), 'mdemat:data:mesh:Graph:InvalidVertices');
            test.verifyError(@() mdemat.data.mesh.Graph([0; 1], [1, 2, 3]), 'mdemat:data:mesh:Graph:InvalidEdges');
            for edges = {[0, 1], [1, 3], [1, 1.5], [1, Inf]}
                test.verifyError(@() mdemat.data.mesh.Graph([0; 1], edges{1}), 'mdemat:data:mesh:Graph:InvalidEdgeIndices');
            end
        end

    end
end
