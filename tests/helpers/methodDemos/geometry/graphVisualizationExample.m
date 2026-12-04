function result = graphVisualizationExample(options)
%% Graph Visualization Examples
%
% This script demonstrates comprehensive usage of the Graph plot method
% to visualize various types of Graph objects in 1D, 2D, and 3D spaces.
% Examples include basic graphs, custom styling, complex geometries, and
% interactive visualization techniques.
%
% See also:
%   mdemat.data.mesh.Graph, mdemat.data.mesh.Graph.plot

arguments
    options.plot (1,1) logical = false
    options.verbose (1,1) logical = false
    options.smoke (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.research (1,1) struct = struct()
    options.seed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite} = 0
end
[options,study]=resolveGeometryStudy(options,struct('RandomVertices',30,'SphereZenithCount',10,'SphereAzimuthCount',16));
studyClock=tic;
originalFigure=get(groot,'CurrentFigure');
figureGuard=onCleanup(@() restoreCurrentFigure(originalFigure));
printLine=@(varargin) printMessage(options.verbose,varargin{:});

% Reproducible samples belong to this demonstration; preserve caller RNG.
randomState = rng;
cleanup = onCleanup(@() rng(randomState));
rng(options.seed, 'twister');

%% Basic 1D Graph Example

% Create simple 1D graph with evenly spaced vertices
vertices1D = (0:5)';  % Column vector of x-coordinates
edges1D = [1, 2; 2, 3; 3, 4; 4, 5; 5, 6]; % Connect adjacent vertices

% Create Graph object
basicGraph1D = mdemat.data.mesh.Graph(vertices1D, edges1D);

% Visualize basic 1D graph
if options.plot
    mdemat.utils.visual.createFigure(name='Basic 1D Graph', makeCurrent=true);
    plot(basicGraph1D);
    title('Basic 1D Graph with Uniform Spacing');
    xlabel('X Position');

end

%% Custom Styled 1D Graph

% Create 1D graph with non-uniform vertex spacing
vertices1DCustom = [0; 0.5; 1.5; 3; 5; 8.5; 10];
edges1DCustom = [1, 2; 2, 3; 3, 4; 4, 5; 5, 6; 6, 7];

% Create Graph object
customGraph1D = mdemat.data.mesh.Graph(vertices1DCustom, edges1DCustom);

% Plot with custom styling options
if options.plot
    mdemat.utils.visual.createFigure(name='Custom Styled 1D Graph', makeCurrent=true);
    plot(customGraph1D, ...
        'vertexColor', 'red', ...
        'vertexSize', 50, ...
        'edgeColor', 'blue', ...
        'edgeWidth', 2);
    title('1D Graph with Custom Styling and Non-uniform Spacing');
    xlabel('X Position');

end

%% 1D Graph with Disconnected Components

% Create 1D graph with gaps between connected components
vertices1DGaps = [0; 1; 2; 3; 5; 6; 7; 9; 10];
edges1DGaps = [1, 2; 2, 3; 3, 4; 5, 6; 6, 7; 8, 9];

% Create Graph object with disconnected segments
gapGraph1D = mdemat.data.mesh.Graph(vertices1DGaps, edges1DGaps);

% Visualize graph with disconnected components
if options.plot
    mdemat.utils.visual.createFigure(name='1D Graph with Disconnected Components', makeCurrent=true);
    plot(gapGraph1D, ...
        'vertexColor', 'green', ...
        'vertexSize', 36);
    title('1D Graph with Disconnected Segments');
    xlabel('X Position');

end

%% Comparison of Multiple 1D Graph Types

if options.plot

    % Uniform spacing figure
    mdemat.utils.visual.createFigure(name='Uniform Vertex Spacing',makeCurrent=true);
    plot(basicGraph1D, ...
        'vertexColor', 'blue', ...
        'vertexSize', 30);
    title('Uniform Vertex Spacing');
    xlabel('X Position');

    % Non-uniform spacing figure
    mdemat.utils.visual.createFigure(name='Non-uniform Vertex Spacing',makeCurrent=true);
    plot(customGraph1D, ...
        'vertexColor', 'red', ...
        'vertexSize', 30);
    title('Non-uniform Vertex Spacing');
    xlabel('X Position');

    % Disconnected components figure
    mdemat.utils.visual.createFigure(name='Disconnected Components',makeCurrent=true);
    plot(gapGraph1D, ...
        'vertexColor', 'green', ...
        'vertexSize', 30);
    title('Disconnected Components');
    xlabel('X Position');

end

%% Enhanced 1D Graph with Custom Annotations

if options.plot
    mdemat.utils.visual.createFigure(name='1D Graph with Custom Labels and Annotations', ...
        makeCurrent=true);

    % Plot base graph
    plot(customGraph1D, ...
        'vertexColor', 'black', ...
        'vertexSize', 40, ...
        'edgeColor', [0.6, 0.6, 0.8], ...
        'edgeWidth', 2);

    % Add vertex labels
    nVertices1D = size(vertices1DCustom, 1);
    for iVertex = 1:nVertices1D
        text(vertices1DCustom(iVertex), 0.1, ...
            sprintf('V%d', iVertex), ...
            'FontSize', 8, ...
            'HorizontalAlignment', 'center');
    end

    % Add edge distance annotations
    nEdges1D = size(edges1DCustom, 1);
    for iEdge = 1:nEdges1D
        vertex1Index = edges1DCustom(iEdge, 1);
        vertex2Index = edges1DCustom(iEdge, 2);
        midpointX = (vertices1DCustom(vertex1Index) + vertices1DCustom(vertex2Index)) / 2;
        edgeLength = abs(vertices1DCustom(vertex2Index) - vertices1DCustom(vertex1Index));
        text(midpointX, -0.1, ...
            sprintf('d=%.1f', edgeLength), ...
            'FontSize', 7, ...
            'HorizontalAlignment', 'center');
    end

    % Enhance plot appearance
    title('1D Graph with Vertex Labels and Edge Distances');
    xlabel('Position');
    grid('minor');

end

%% Basic 2D Graph Examples

% Create simple square graph
vertices2DSquare = [0, 0; 1, 0; 1, 1; 0, 1];
edges2DSquare = [1, 2; 2, 3; 3, 4; 4, 1];
squareGraph = mdemat.data.mesh.Graph(vertices2DSquare, edges2DSquare);

% Plot basic square
if options.plot
    mdemat.utils.visual.createFigure(name='Basic 2D Square Graph', makeCurrent=true);
    plot(squareGraph);
    title('Simple Square Graph');

    % Plot square with custom styling
    mdemat.utils.visual.createFigure(name='Custom Styled 2D Square Graph', makeCurrent=true);
    plot(squareGraph, ...
        'vertexColor', 'red', ...
        'vertexSize', 50, ...
        'edgeColor', 'blue', ...
        'edgeWidth', 2);
    title('Square Graph with Custom Styling');

end

%% Complex 2D Grid Graph

% Generate grid coordinates
gridSize = 5;
gridSpacing = 0.5;
[gridX, gridY] = meshgrid(0:gridSpacing:gridSize-gridSpacing, ...
                          0:gridSpacing:gridSize-gridSpacing);
vertices2DGrid = [gridX(:), gridY(:)];

% Calculate grid dimensions
nRowsGrid = size(gridX, 1);
nColsGrid = size(gridX, 2);

% Generate horizontal edges
edgesHorizontal = zeros(nRowsGrid*(nColsGrid-1),2);
for iRow = 1:nRowsGrid
    for jCol = 1:(nColsGrid-1)
        vertex1Index = (iRow-1)*nColsGrid + jCol;
        vertex2Index = vertex1Index + 1;
        row=(iRow-1)*(nColsGrid-1)+jCol;
        edgesHorizontal(row,:)=[vertex1Index,vertex2Index];
    end
end

% Generate vertical edges
edgesVertical = zeros((nRowsGrid-1)*nColsGrid,2);
for iRow = 1:(nRowsGrid-1)
    for jCol = 1:nColsGrid
        vertex1Index = (iRow-1)*nColsGrid + jCol;
        vertex2Index = vertex1Index + nColsGrid;
        row=(iRow-1)*nColsGrid+jCol;
        edgesVertical(row,:)=[vertex1Index,vertex2Index];
    end
end

% Combine all edges
edges2DGrid = [edgesHorizontal; edgesVertical];
gridGraph2D = mdemat.data.mesh.Graph(vertices2DGrid, edges2DGrid);

% Visualize 2D grid
if options.plot
    mdemat.utils.visual.createFigure(name='2D Grid Graph', makeCurrent=true);
    plot(gridGraph2D, 'vertexSize', 25);
    title(sprintf('2D Grid Graph (%dx%d)', nRowsGrid, nColsGrid));

end

%% 3D Graph Examples

% Create cube vertices and edges
vertices3DCube = [
    0, 0, 0;  % Vertex 1
    1, 0, 0;  % Vertex 2
    1, 1, 0;  % Vertex 3
    0, 1, 0;  % Vertex 4
    0, 0, 1;  % Vertex 5
    1, 0, 1;  % Vertex 6
    1, 1, 1;  % Vertex 7
    0, 1, 1   % Vertex 8
];

edges3DCube = [
    % Bottom face edges
    1, 2; 2, 3; 3, 4; 4, 1;
    % Top face edges
    5, 6; 6, 7; 7, 8; 8, 5;
    % Vertical edges
    1, 5; 2, 6; 3, 7; 4, 8
];

cubeGraph = mdemat.data.mesh.Graph(vertices3DCube, edges3DCube);

% Visualize 3D cube
if options.plot
    mdemat.utils.visual.createFigure(name='3D Cube Graph', makeCurrent=true);
    plot(cubeGraph, ...
        'vertexColor', 'green', ...
        'vertexSize', 50);
    title('3D Cube Graph');
    view(30, 30);

end

%% Random 3D Graph with Nearest Neighbor Connectivity

% Generate random vertices in 3D space
nVerticesRandom = study.RandomVertices;
vertices3DRandom = rand(nVerticesRandom, 3);

% Connect each vertex to its nearest neighbors
nNearestNeighbors = 3;
edges3DRandom = zeros(nVerticesRandom*nNearestNeighbors,2);
edgeCount=0;

for iVertex = 1:nVerticesRandom
    % Calculate distances to all other vertices
    distances = inf(nVerticesRandom, 1);
    for jVertex = 1:nVerticesRandom
        if iVertex ~= jVertex
            distances(jVertex) = norm(vertices3DRandom(iVertex, :) - ...
                                    vertices3DRandom(jVertex, :));
        end
    end

    % Find nearest neighbors
    [~, nearestIndices] = sort(distances);
    for kNeighbor = 1:nNearestNeighbors
        neighborIndex = nearestIndices(kNeighbor);
        % Avoid duplicate edges by ensuring consistent ordering
        if iVertex < neighborIndex
            edgeCount=edgeCount+1;
            edges3DRandom(edgeCount,:)=[iVertex,neighborIndex];
        end
    end
end

edges3DRandom=edges3DRandom(1:edgeCount,:);
randomGraph3D = mdemat.data.mesh.Graph(vertices3DRandom, edges3DRandom);

% Visualize random 3D graph
if options.plot
    mdemat.utils.visual.createFigure(name='Random 3D Graph with Nearest Neighbors', makeCurrent=true);
    plot(randomGraph3D, ...
        'vertexColor', 'blue', ...
        'edgeWidth', 0.5);
    title(sprintf('Random 3D Graph - %d Nearest Neighbors', nNearestNeighbors));
    view(40, 35);

end

%% Independent 3D Graph Comparison

if options.plot

    % Cube graph figure
    mdemat.utils.visual.createFigure(name='Structured Cube Graph',makeCurrent=true);
    plot(cubeGraph, ...
        'vertexColor', 'red', ...
        'edgeColor', 'black');
    title('Structured Cube Graph');
    view(30, 30);

    % Random graph figure
    mdemat.utils.visual.createFigure(name='Random 3D Graph',makeCurrent=true);
    plot(randomGraph3D, ...
        'vertexColor', [0, 0.7, 0.3], ...
        'edgeColor', [0.7, 0.7, 0.7]);
    title('Random 3D Graph');
    view(40, 35);

end

%% Spherical Graph Example

% Generate vertices on sphere surface
nThetaPoints = study.SphereZenithCount;
nPhiPoints = study.SphereAzimuthCount;
thetaValues = linspace(0, pi, nThetaPoints);
phiValues = linspace(0, 2*pi, nPhiPoints);
[thetaMesh, phiMesh] = ndgrid(thetaValues, phiValues);

% Convert spherical to Cartesian coordinates
sphereX = sin(thetaMesh) .* cos(phiMesh);
sphereY = sin(thetaMesh) .* sin(phiMesh);
sphereZ = cos(thetaMesh);

% Reshape coordinate arrays to vertex list
vertices3DSphere = [sphereX(:), sphereY(:), sphereZ(:)];

% Create connectivity along latitude lines
edgesLatitude = zeros(nThetaPoints*nPhiPoints,2);
for iThetaPoint = 1:nThetaPoints
    for jPhiPoint = 1:(nPhiPoints-1)
        vertex1Index = (jPhiPoint-1)*nThetaPoints + iThetaPoint;
        vertex2Index = jPhiPoint*nThetaPoints + iThetaPoint;
        row=(iThetaPoint-1)*nPhiPoints+jPhiPoint;
        edgesLatitude(row,:)=[vertex1Index,vertex2Index];
    end
    % Connect last point to first in each latitude circle
    vertex1Index = (nPhiPoints-1)*nThetaPoints + iThetaPoint;
    vertex2Index = iThetaPoint;
    edgesLatitude(iThetaPoint*nPhiPoints,:)=[vertex1Index,vertex2Index];
end

% Create connectivity along longitude lines
edgesLongitude = zeros((nThetaPoints-1)*nPhiPoints,2);
for iThetaPoint = 1:(nThetaPoints-1)
    for jPhiPoint = 1:nPhiPoints
        vertex1Index = (jPhiPoint-1)*nThetaPoints + iThetaPoint;
        vertex2Index = vertex1Index + 1;
        row=(iThetaPoint-1)*nPhiPoints+jPhiPoint;
        edgesLongitude(row,:)=[vertex1Index,vertex2Index];
    end
end

% Combine all spherical edges
edges3DSphere = [edgesLatitude; edgesLongitude];
sphereGraph = mdemat.data.mesh.Graph(vertices3DSphere, edges3DSphere);

% Visualize spherical graph
if options.plot
    mdemat.utils.visual.createFigure(name='Spherical Graph', makeCurrent=true);
    plot(sphereGraph, ...
        'vertexSize', 20, ...
        'edgeColor', [0.5, 0.5, 0.8], ...
        'edgeWidth', 1);
    title('Sphere-like Graph Structure');
    axis('equal', 'tight');
    view(30, 20);

end

%% Visualization Options Demonstration

if options.plot

    % Vertices only
    mdemat.utils.visual.createFigure(name='Vertices Only',makeCurrent=true);
    plot(gridGraph2D, 'edgeColor', 'none');
    title('Vertices Only');

    % Edges only
    mdemat.utils.visual.createFigure(name='Edges Only',makeCurrent=true);
    plot(gridGraph2D, 'vertexColor', 'none');
    title('Edges Only');

    % Color-coded vertices by distance from origin
    mdemat.utils.visual.createFigure(name='Distance from Origin',makeCurrent=true);
    distancesFromOrigin = sqrt(sum(gridGraph2D.Vertices.^2, 2));
    scatter(gridGraph2D.Vertices(:, 1), gridGraph2D.Vertices(:, 2), ...
            50, distancesFromOrigin, 'filled');
    hold('on');
    plot(gridGraph2D, ...
        'vertexColor', 'none', ...
        'edgeColor', [0.7, 0.7, 0.7]);
    title('Color-coded by Distance from Origin');
    colorbar;

    % Custom edge styling based on edge length
    mdemat.utils.visual.createFigure(name='Edge Styling by Length',makeCurrent=true);
    hold('on');
    nEdgesGrid = size(gridGraph2D.Edges, 1);
    for iEdge = 1:nEdgesGrid
        vertex1Index = gridGraph2D.Edges(iEdge, 1);
        vertex2Index = gridGraph2D.Edges(iEdge, 2);
        edgeStartX = gridGraph2D.Vertices(vertex1Index, 1);
        edgeEndX = gridGraph2D.Vertices(vertex2Index, 1);
        edgeStartY = gridGraph2D.Vertices(vertex1Index, 2);
        edgeEndY = gridGraph2D.Vertices(vertex2Index, 2);

        % Calculate edge length and apply color coding
        edgeLength = norm(gridGraph2D.Vertices(vertex1Index, :) - ...
                         gridGraph2D.Vertices(vertex2Index, :));
        plot([edgeStartX, edgeEndX], [edgeStartY, edgeEndY], '-', ...
            'Color', [0, 0.5, min(1, edgeLength*2)], ...
            'LineWidth', 1 + edgeLength*3);
    end
    scatter(gridGraph2D.Vertices(:, 1), gridGraph2D.Vertices(:, 2), ...
            25, 'black', 'filled');
    title('Custom Edge Styling by Length');
    axis('equal');

end

%% Interactive 3D Graph Exploration

if options.plot
    mdemat.utils.visual.createFigure(name='Interactive 3D Graph Exploration', ...
        size=[800, 600], ...
        makeCurrent=true);
    plot(randomGraph3D, ...
        'vertexColor', 'red', ...
        'vertexSize', 40, ...
        'edgeColor', 'blue', ...
        'edgeWidth', 1.5);
    title('Interactive 3D Graph - Use Mouse to Rotate, Pan, and Zoom');
    view(40, 35);
    axis('equal');
    grid('on');
    rotate3d('on');

    % Display usage instructions
    printLine('\n=== Interactive Graph Exploration ===\n');
    printLine('The "Interactive 3D Graph Exploration" figure supports:\n');
    printLine('- Click and drag to rotate the view\n');
    printLine('- Scroll to zoom in/out\n');
    printLine('- Right-click and drag to pan\n');
    printLine('- Double-click to reset view\n\n');

end

printLine('=== Graph Statistics Summary ===\n');
printLine('1D Basic Graph: %d vertices, %d edges\n', ...
        basicGraph1D.NVertices, basicGraph1D.NEdges);
printLine('2D Grid Graph: %d vertices, %d edges\n', ...
        gridGraph2D.NVertices, gridGraph2D.NEdges);
printLine('3D Cube Graph: %d vertices, %d edges\n', ...
        cubeGraph.NVertices, cubeGraph.NEdges);
printLine('3D Random Graph: %d vertices, %d edges\n', ...
        randomGraph3D.NVertices, randomGraph3D.NEdges);
printLine('3D Sphere Graph: %d vertices, %d edges\n', ...
        sphereGraph.NVertices, sphereGraph.NEdges);
result = struct('schemaVersion', 1, 'basic', basicGraph1D, 'custom', customGraph1D, ...
    'grid', gridGraph2D, 'cube', cubeGraph, 'random', randomGraph3D, 'sphere', sphereGraph);

objects={basicGraph1D,customGraph1D,gridGraph2D,cubeGraph,randomGraph3D,sphereGraph};
names=["Basic";"Custom";"Grid";"Cube";"Random";"Sphere"];
vertices=cellfun(@(g)g.NVertices,objects).';edges=cellfun(@(g)g.NEdges,objects).';
dimensions=cellfun(@(g)g.NDims,objects).';
tables=struct('Topology',table(names,dimensions,vertices,edges, ...
    'VariableNames',{'Graph','Dimensions','Vertices','Edges'}));
result=finishGeometryStudy(result,tables,options,mfilename,toc(studyClock),study);

end

function printMessage(enabled,varargin)
if enabled,fprintf(varargin{:});end
end
