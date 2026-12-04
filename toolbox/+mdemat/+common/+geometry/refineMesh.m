function refined = refineMesh(mesh, levels, options)
%REFINEMESH Construct a uniformly refined Grid or simplicial mesh.
%   R=refineMesh(M,L) bisects each grid interval or splits each d-simplex
%   into 2^d children per level, for d=1,2,3. L=0 returns M unchanged.
%   Geometry/IDs, positive orientation and periodic matching are retained.
%   Native data classes never call this common-layer generating algorithm.
%
%   A restored mesh can retain valid periodic maps without knowing
%   their generating definition. In that case positive refinement requires
%   periodicity=struct('Bounds',bounds,'Tolerance',tol). The supplied lattice
%   must reproduce its existing vertex/face relations; no silent nonperiodic
%   fallback is permitted. Known definitions need no extra input.
arguments
    mesh (1, 1) mdemat.data.mesh.Mesh
    levels (1, 1) double {mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative} = 1
    options.periodicity (1, 1) struct = struct()
end
if levels == 0
    refined = mesh;
    return;
end
if isa(mesh, 'mdemat.data.mesh.Grid')
    assert(isempty(fieldnames(options.periodicity)), ...
        'mdemat:geometry:refineMesh:InvalidPeriodicity', ...
        'Grid periodic neighbors are intrinsic index queries, not saved simplex mappings.');
    refined = refineGrid(mesh, levels);
    return;
end
assert(isa(mesh, 'mdemat.data.mesh.Triangulation'), ...
    'mdemat:geometry:refineMesh:UnsupportedMesh', ...
    'Refinement supports Grid and Triangulation data.');
assert(mesh.NDims <= 3, 'mdemat:geometry:refineMesh:UnsupportedDimension', ...
    'Simplicial refinement supports dimensions one to three.');
assert(mesh.NElements <= floor(1e7/2^(levels*mesh.NDims)), ...
    'mdemat:geometry:refineMesh:Capacity', 'Refinement exceeds the element budget.');
definition = mesh.Periodicity;
if ~isempty(fieldnames(options.periodicity))
    candidate = options.periodicity;
    assert(isequal(sort(fieldnames(candidate)), {'Bounds'; 'Tolerance'}), ...
        'mdemat:geometry:refineMesh:InvalidPeriodicity', ...
        'Supply exactly Bounds and Tolerance as the periodic definition.');
    if ~isempty(definition.Bounds)
        assert(isequal(reshape(candidate.Bounds, [], 1), definition.Bounds) && ...
            isequal(candidate.Tolerance, definition.Tolerance), ...
            'mdemat:geometry:refineMesh:ConflictingPeriodicity', ...
            'An explicit definition must agree with the mesh definition.');
    end
    definition = candidate;
end
hasRelations = nnz(mesh.FaceToFaceTable) > 0 || ...
    any(cellfun(@nnz, mesh.VertexToVertexTables) > 0);
if isempty(definition.Bounds)
    assert(~hasRelations, 'mdemat:geometry:refineMesh:MissingPeriodicityDefinition', ...
        'Legacy periodic maps need an explicit compatible Bounds/Tolerance definition before refinement.');
else
    matched = mdemat.common.geometry.matchPeriodicFaces(mesh, ...
        definition.Bounds, definition.Tolerance);
    assert(isequal(matched.FaceMap, mesh.FaceToFaceTable) && ...
        isequal(vertexRelations(matched.VertexMaps, mesh.NVertices), ...
        vertexRelations(mesh.VertexToVertexTables, mesh.NVertices)), ...
        'mdemat:geometry:refineMesh:InconsistentPeriodicity', ...
        'The periodic definition must reproduce the existing vertex and face relations.');
end
vertices = mesh.Vertices;
elements = mesh.Elements;
for level = 1:levels
    switch mesh.NDims
        case 1, [vertices, elements] = refineLines(vertices, elements);
        case 2, [vertices, elements] = refineTriangles(vertices, elements);
        case 3, [vertices, elements] = refineTetrahedra(vertices, elements);
    end
end
refined = mdemat.data.mesh.Triangulation(vertices, elements);
if ~isempty(definition.Bounds)
    refined.setPeriodicity(mdemat.common.geometry.matchPeriodicFaces( ...
        refined, definition.Bounds, definition.Tolerance));
end
end

function refined = refineGrid(mesh, levels)
factor = 2^levels;
assert(all(mesh.Resolution <= floor(1e7/factor)), ...
    'mdemat:geometry:refineMesh:Capacity', 'Refinement exceeds the grid axis budget.');
if mesh.IsUniform
    refined = mdemat.data.mesh.Grid.uniform(mesh.BBox, mesh.Resolution*factor);
    return;
end
axes = mesh.Vertices;
for axis = 1:mesh.NDims
    points = zeros(1, mesh.Resolution(axis)*factor+1);
    points(1) = axes{axis}(1);
    for interval = 1:mesh.Resolution(axis)
        local = linspace(axes{axis}(interval), axes{axis}(interval+1), factor+1);
        points((interval-1)*factor+(2:factor+1)) = local(2:end);
    end
    axes{axis} = points;
end
refined = mdemat.data.mesh.Grid(axes);
end

function relations = vertexRelations(maps, count)
relations = sparse(count, count);
for index = 1:numel(maps), relations = relations+maps{index}; end
relations = spones(relations);
end
function [V, E] = refineLines(V0, E0)
    % REFINELINES Refine 1D line segments by midpoint subdivision.
    %
    %   [V, E] = refineLines(V0, E0) subdivides each line segment into
    %   two segments by adding midpoint vertices.

    % < Start with original vertices
    V = V0;

    % < Get vertex coordinates for line endpoints
    V1 = V(E0(:, 1), :); % Start points [nElements × nDims]
    V2 = V(E0(:, 2), :); % End points [nElements × nDims]

    % < Compute midpoints for each line segment
    midpoints = V1 / 2 + V2 / 2; % [nElements × nDims]

    % < Append midpoints to vertex list
    V = [V; midpoints];

    % < Indices of new midpoint vertices
    midpointIndices = size(V0, 1) + (1:size(E0, 1))';

    % < Create refined elements: each original line becomes two lines
    E = zeros(2 * size(E0, 1), 2);
    E(1:2:end, :) = [E0(:, 1), midpointIndices]; % First half: start to midpoint
    E(2:2:end, :) = [midpointIndices, E0(:, 2)]; % Second half: midpoint to end
end

function [V, E] = refineTriangles(V0, E0)
    % REFINETRIANGLES Refine triangular elements by edge subdivision.
    %
    %   [V, E] = refineTriangles(V0, E0) subdivides each triangle into
    %   four triangles by adding midpoint vertices on all edges.
    %
    % Notes:
    %   Each triangle is subdivided into 4 sub-triangles:
    %   - 3 corner triangles (one at each original vertex)
    %   - 1 central triangle (connecting the 3 edge midpoints)

    nV = size(V0, 1);
    nE = size(E0, 1);

    % < Extract all triangle edges (each triangle contributes 3 edges)
    allEdges = [E0(:, [1, 2]); E0(:, [2, 3]); E0(:, [3, 1])]; % [3×nE × 2]

    % < Sort edge vertices for canonical representation
    sortedEdges = sort(allEdges, 2);

    % < Find unique edges and their midpoints
    [uniqueEdges, ~, edgeID] = unique(sortedEdges, 'rows');
    nUniqueEdges = size(uniqueEdges, 1);

    % < Compute edge midpoints
    midpoints = V0(uniqueEdges(:, 1), :) / 2 + V0(uniqueEdges(:, 2), :) / 2;

    % < Append midpoints to vertex list
    V = [V0; midpoints];

    % < Map edge IDs to midpoint vertex indices
    midpointIndices = nV + (1:nUniqueEdges).';
    edgeMidpoints = midpointIndices(edgeID);

    % < Extract midpoint indices for each triangle's three edges
    I12 = edgeMidpoints(1:nE); % Midpoint of edge v1-v2
    I23 = edgeMidpoints(nE + 1:2 * nE); % Midpoint of edge v2-v3
    I31 = edgeMidpoints(2 * nE + 1:end); % Midpoint of edge v3-v1

    % < Original triangle vertex indices
    v1 = E0(:, 1);
    v2 = E0(:, 2);
    v3 = E0(:, 3);

    % < Create 4 sub-triangles per original triangle
    E = zeros(4 * nE, 3);
    E(4 * (0:nE - 1) + 1, :) = [v1, I12, I31]; % Corner triangle at v1
    E(4 * (0:nE - 1) + 2, :) = [v2, I23, I12]; % Corner triangle at v2
    E(4 * (0:nE - 1) + 3, :) = [v3, I31, I23]; % Corner triangle at v3
    E(4 * (0:nE - 1) + 4, :) = [I12, I23, I31]; % Central triangle
end

function [V, E] = refineTetrahedra(V0, E0)
    % REFINETETRAHEDRA Refine tetrahedral elements by edge subdivision.
    %
    %   [V, E] = refineTetrahedra(V0, E0) subdivides each tetrahedron into
    %   eight tetrahedra by adding midpoint vertices on all edges.
    %
    % Notes:
    %   Each tetrahedron has 6 edges, creating 6 new midpoint vertices.
    %   The 8 sub-tetrahedra consist of:
    %   - 4 corner tetrahedra (one at each original vertex)
    %   - 4 interior tetrahedra (connecting midpoints)

    nV = size(V0, 1);
    nE = size(E0, 1);

    % < Define the 6 edges of a tetrahedron (vertex index pairs)
    edgePairs = [1, 2; 1, 3; 1, 4; 2, 3; 2, 4; 3, 4];

    % < Extract all edges from all tetrahedra
    allEdges = reshape(E0(:, edgePairs), [], 2); % [6×nE × 2]

    % < Sort edge vertices for canonical representation
    sortedEdges = sort(allEdges, 2);

    % < Find unique edges and compute their midpoints
    [uniqueEdges, ~, edgeID] = unique(sortedEdges, 'rows');
    midpoints = V0(uniqueEdges(:, 1), :) / 2 + V0(uniqueEdges(:, 2), :) / 2;

    % < Append midpoints to vertex list
    V = [V0; midpoints];

    % < Map edges to midpoint indices for each tetrahedron
    midpointIndices = nV + (1:size(uniqueEdges, 1));
    edgeMidpoints = reshape(midpointIndices(edgeID), nE, 6); % [nE × 6]

    % < Extract midpoint indices for each tetrahedron's 6 edges
    m12 = edgeMidpoints(:, 1); % Midpoint of edge v1-v2
    m13 = edgeMidpoints(:, 2); % Midpoint of edge v1-v3
    m14 = edgeMidpoints(:, 3); % Midpoint of edge v1-v4
    m23 = edgeMidpoints(:, 4); % Midpoint of edge v2-v3
    m24 = edgeMidpoints(:, 5); % Midpoint of edge v2-v4
    m34 = edgeMidpoints(:, 6); % Midpoint of edge v3-v4

    % < Original tetrahedron vertex indices
    v1 = E0(:, 1);
    v2 = E0(:, 2);
    v3 = E0(:, 3);
    v4 = E0(:, 4);

    % < Create 8 sub-tetrahedra per original tetrahedron
    E = zeros(8 * nE, 4);

    % < Corner tetrahedra (one at each original vertex)
    E(8 * (0:nE - 1) + 1, :) = [v1, m12, m13, m14]; % Corner at v1
    E(8 * (0:nE - 1) + 2, :) = [v2, m12, m23, m24]; % Corner at v2
    E(8 * (0:nE - 1) + 3, :) = [v3, m13, m23, m34]; % Corner at v3
    E(8 * (0:nE - 1) + 4, :) = [v4, m14, m24, m34]; % Corner at v4

    % < Interior tetrahedra (connecting midpoints)
    E(8 * (0:nE - 1) + 5, :) = [m12, m13, m23, m14]; % Interior tetrahedron 1
    E(8 * (0:nE - 1) + 6, :) = [m12, m23, m24, m14]; % Interior tetrahedron 2
    E(8 * (0:nE - 1) + 7, :) = [m13, m23, m34, m14]; % Interior tetrahedron 3
    E(8 * (0:nE - 1) + 8, :) = [m23, m24, m34, m14]; % Interior tetrahedron 4
end
