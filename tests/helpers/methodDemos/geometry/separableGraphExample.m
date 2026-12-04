function result = separableGraphExample(options)
%% SeparableGraph Visualization Examples
%
% This script demonstrates comprehensive usage of the SeparableGraph plot method
% class to visualize SeparableGraph objects across different dimensions.
% Examples include memory-efficient visualization, subsampling techniques,
% projection methods for high-dimensional cases, and performance comparisons
% with full Graph representations.
%
% See also:
%   mdemat.data.mesh.SeparableGraph, mdemat.data.mesh.SeparableGraph.plot,
%   mdemat.data.mesh.Graph, mdemat.data.mesh.Graph.plot

arguments
    options.plot (1,1) logical = false
    options.verbose (1,1) logical = false
    options.smoke (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.research (1,1) struct = struct()
end
[options,study]=resolveGeometryStudy(options,struct('MemoryVertices',50));
studyClock=tic;
originalFigure=get(groot,'CurrentFigure');
figureGuard=onCleanup(@() restoreCurrentFigure(originalFigure));
printLine=@(varargin) printMessage(options.verbose,varargin{:});

% This explicit visualization entry creates owned figures and leaves existing figures intact.

%% Basic 1D SeparableGraph Example

% Create 1D separable graph with uniform spacing
nVertices1D = 20;
vertices1D = {linspace(0, 10, nVertices1D)};
edges1D = {[(1:nVertices1D-1)', (2:nVertices1D)']};
separableGraph1D = mdemat.data.mesh.SeparableGraph(vertices1D, edges1D);

% Visualize 1D separable graph
if options.plot
    mdemat.utils.visual.createFigure(name='1D SeparableGraph Visualization', makeCurrent=true);
    plot(separableGraph1D, ...
        'vertexColor', 'red', ...
        'vertexSize', 30);
    title('1D SeparableGraph with Uniform Vertex Distribution');

    % Display graph properties
    printLine('=== 1D SeparableGraph Properties ===\n');
    printLine('Dimensions: %d\n', separableGraph1D.NDims);
    printLine('Vertices per dimension: %s\n', mat2str(separableGraph1D.NVertices));
    printLine('Total vertices: %d\n', separableGraph1D.NTotalVertices);
    printLine('Total edges: %d\n', separableGraph1D.NTotalEdges);

end

%% 2D SeparableGraph Grid Example

% Create 2D separable graph representing a structured grid
nVerticesX = 10;
nVerticesY = 8;
vertices2D = {linspace(0, 5, nVerticesX), linspace(0, 4, nVerticesY)};
edges2D = {[(1:nVerticesX-1)', (2:nVerticesX)'], ...
           [(1:nVerticesY-1)', (2:nVerticesY)']};
separableGraph2D = mdemat.data.mesh.SeparableGraph(vertices2D, edges2D);

% Visualize 2D separable graph
if options.plot
    mdemat.utils.visual.createFigure(name='2D SeparableGraph Grid Visualization', makeCurrent=true);
    plot(separableGraph2D, ...
        'vertexColor', 'blue', ...
        'edgeColor', [0.5, 0.5, 0.5], ...
        'vertexSize', 25);
    title('2D SeparableGraph Grid Structure');

    % Display graph properties
    printLine('\n=== 2D SeparableGraph Properties ===\n');
    printLine('Dimensions: %d\n', separableGraph2D.NDims);
    printLine('Vertices per dimension: %s\n', mat2str(separableGraph2D.NVertices));
    printLine('Total vertices: %d\n', separableGraph2D.NTotalVertices);
    printLine('Total edges: %d\n', separableGraph2D.NTotalEdges);

end

%% 3D SeparableGraph Cube Example

% Create 3D separable graph representing a structured cube
nVerticesCube = 4;
vertices3D = {linspace(0, 3, nVerticesCube), ...
              linspace(0, 3, nVerticesCube), ...
              linspace(0, 3, nVerticesCube)};
edges3D = {[(1:nVerticesCube-1)', (2:nVerticesCube)'], ...
           [(1:nVerticesCube-1)', (2:nVerticesCube)'], ...
           [(1:nVerticesCube-1)', (2:nVerticesCube)']};
separableGraph3D = mdemat.data.mesh.SeparableGraph(vertices3D, edges3D);

% Visualize 3D separable graph
if options.plot
    mdemat.utils.visual.createFigure(name='3D SeparableGraph Cube Visualization', makeCurrent=true);
    plot(separableGraph3D, ...
        'vertexSize', 40, ...
        'edgeWidth', 1.5);
    title('3D SeparableGraph Cube Structure');
    view(45, 30);

    % Display graph properties
    printLine('\n=== 3D SeparableGraph Properties ===\n');
    printLine('Dimensions: %d\n', separableGraph3D.NDims);
    printLine('Vertices per dimension: %s\n', mat2str(separableGraph3D.NVertices));
    printLine('Total vertices: %d\n', separableGraph3D.NTotalVertices);
    printLine('Total edges: %d\n', separableGraph3D.NTotalEdges);

end

%% Large 3D SeparableGraph with Subsampling

% Create larger 3D grid that demonstrates subsampling functionality
nVerticesLarge = 20;
vertices3DLarge = {linspace(0, 3, nVerticesLarge), ...
                   linspace(0, 3, nVerticesLarge), ...
                   linspace(0, 3, nVerticesLarge)};

% Generate edge connectivity for each dimension
edges3DLarge = cell(1, 3);
for iDim = 1:3
    edges3DLarge{iDim} = [(1:nVerticesLarge-1)', (2:nVerticesLarge)'];
end

separableGraph3DLarge = mdemat.data.mesh.SeparableGraph(vertices3DLarge, edges3DLarge);

% Visualize with automatic subsampling for large graphs
if options.plot
    mdemat.utils.visual.createFigure(name='Large 3D SeparableGraph with Subsampling', makeCurrent=true);
    plot(separableGraph3DLarge, ...
        'vertexSize', 30, ...
        'maxVertices', 1000);  % Trigger subsampling
    title('Large 3D SeparableGraph (Automatically Subsampled)');

    % Display large graph properties
    printLine('\n=== Large 3D SeparableGraph Properties ===\n');
    printLine('Dimensions: %d\n', separableGraph3DLarge.NDims);
    printLine('Vertices per dimension: %s\n', mat2str(separableGraph3DLarge.NVertices));
    printLine('Total vertices: %d\n', separableGraph3DLarge.NTotalVertices);
    printLine('Total edges: %d\n', separableGraph3DLarge.NTotalEdges);

end

%% High-Dimensional SeparableGraph with Projection

% Create 4D separable graph for projection demonstration
nVertices4D = 3;
vertices4D = {linspace(0, 2, nVertices4D), ...
              linspace(0, 2, nVertices4D), ...
              linspace(0, 2, nVertices4D), ...
              linspace(0, 2, nVertices4D)};

% Generate connectivity for 4D hypercube
edges4D = cell(1, 4);
for iDim = 1:4
    edges4D{iDim} = [1, 2; 2, 3];
end

separableGraph4D = mdemat.data.mesh.SeparableGraph(vertices4D, edges4D);

% Visualize with default projection (first 3 dimensions)
if options.plot
    mdemat.utils.visual.createFigure(name='4D SeparableGraph - Default Projection', makeCurrent=true);
    plot(separableGraph4D, ...
        'vertexColor', 'green', ...
        'vertexSize', 50);
    title('4D SeparableGraph - Default Projection (Dims 1,2,3)');

    % Visualize with alternative projection
    mdemat.utils.visual.createFigure(name='4D SeparableGraph - Alternative Projection', ...
        makeCurrent=true);
    plot(separableGraph4D, ...
        'vertexColor', 'magenta', ...
        'vertexSize', 50, ...
        'projectionDims', [2, 3, 4]);
    title('4D SeparableGraph - Alternative Projection (Dims 2,3,4)');

    % Display 4D graph properties
    printLine('\n=== 4D SeparableGraph Properties ===\n');
    printLine('Dimensions: %d\n', separableGraph4D.NDims);
    printLine('Vertices per dimension: %s\n', mat2str(separableGraph4D.NVertices));
    printLine('Total vertices: %d\n', separableGraph4D.NTotalVertices);
    printLine('Total edges: %d\n', separableGraph4D.NTotalEdges);

end

%% Comparison: SeparableGraph vs Full Graph Representation

% Convert 2D separable graph to full representation
fullGraph2D = separableGraph2D.full();

% Visualize both representations in independent windows
if options.plot

    % SeparableGraph visualization
    mdemat.utils.visual.createFigure(name='SeparableGraph Representation',makeCurrent=true);
    plot(separableGraph2D, ...
        'vertexColor', 'blue', ...
        'edgeColor', 'red');
    title('SeparableGraph Representation');

    % Full Graph visualization
    mdemat.utils.visual.createFigure(name='Full Graph Representation',makeCurrent=true);
    plot(fullGraph2D, ...
        'vertexColor', 'blue', ...
        'edgeColor', 'red');
    title('Full Graph Representation');

end

%% Memory Usage Analysis and Comparison

% Create medium-sized 3D grid for memory analysis
nVerticesMedium = study.MemoryVertices;
vertices3DMedium = {linspace(0, 3, nVerticesMedium), ...
                    linspace(0, 3, nVerticesMedium), ...
                    linspace(0, 3, nVerticesMedium)};

% Generate connectivity for medium-sized graph
edges3DMedium = cell(1, 3);
for iDim = 1:3
    edges3DMedium{iDim} = [(1:nVerticesMedium-1)', (2:nVerticesMedium)'];
end

separableGraphMedium = mdemat.data.mesh.SeparableGraph(vertices3DMedium, edges3DMedium);

% Convert to full graph representation for comparison
printLine('\n=== Converting SeparableGraph to Full Graph ===\n');
printLine('Converting %dx%dx%d grid to full representation...\n', ...
        nVerticesMedium, nVerticesMedium, nVerticesMedium);
fullGraphMedium = separableGraphMedium.full();

% Analyze memory usage of both representations
separableInfo = whos('separableGraphMedium');
fullInfo = whos('fullGraphMedium');

% Analyze component memory usage
separableVerticesData = separableGraphMedium.Vertices; %#ok<NASGU> Used by whos(name) below.
separableEdgesData = separableGraphMedium.Edges; %#ok<NASGU> Used by whos(name) below.
fullVerticesData = fullGraphMedium.Vertices; %#ok<NASGU> Used by whos(name) below.
fullEdgesData = fullGraphMedium.Edges; %#ok<NASGU> Used by whos(name) below.

separableVerticesInfo = whos('separableVerticesData');
separableEdgesInfo = whos('separableEdgesData');
fullVerticesInfo = whos('fullVerticesData');
fullEdgesInfo = whos('fullEdgesData');

% Display detailed memory comparison
printLine('\n=== Memory Usage Analysis ===\n');
printLine('SeparableGraph object total: %.2f KB\n', separableInfo.bytes/1024);
printLine('Full Graph object total: %.2f KB\n', fullInfo.bytes/1024);
printLine('\nDetailed breakdown:\n');
printLine('  SeparableGraph vertices (factored): %.2f KB\n', separableVerticesInfo.bytes/1024);
printLine('  SeparableGraph edges (factored): %.2f KB\n', separableEdgesInfo.bytes/1024);
printLine('  Full Graph vertices (expanded): %.2f KB\n', fullVerticesInfo.bytes/1024);
printLine('  Full Graph edges (expanded): %.2f KB\n', fullEdgesInfo.bytes/1024);

% Calculate memory efficiency
separableDataTotal = separableVerticesInfo.bytes + separableEdgesInfo.bytes;
fullDataTotal = fullVerticesInfo.bytes + fullEdgesInfo.bytes;
memoryReductionFactor = fullDataTotal / separableDataTotal;

printLine('\nMemory efficiency:\n');
printLine('  SeparableGraph data total: %.2f KB\n', separableDataTotal/1024);
printLine('  Full Graph data total: %.2f KB\n', fullDataTotal/1024);
printLine('  Memory reduction factor: %.1fx\n', memoryReductionFactor);

%% Theoretical Memory Scaling Analysis

printLine('\n=== Theoretical Scaling Analysis ===\n');

% Analyze theoretical memory requirements for larger grids
gridSizes = [10, 50, 100, 200];
nGridSizes = length(gridSizes);

printLine('Grid Size | SeparableGraph (MB) | Full Graph (MB) | Reduction Factor\n');
printLine('----------|---------------------|-----------------|------------------\n');

for iSize = 1:nGridSizes
    gridSize = gridSizes(iSize);

    % Calculate theoretical memory for SeparableGraph
    % Each dimension stores n vertices and (n-1) edges
    separableVerticesMemory = 3 * gridSize * 8; % 3 dims, 8 bytes per double
    separableEdgesMemory = 3 * (gridSize-1) * 2 * 8; % 3 dims, 2 indices per edge
    separableTotal = separableVerticesMemory + separableEdgesMemory;

    % Calculate theoretical memory for full Graph
    % Total vertices: n^3, each with 3 coordinates
    fullVerticesMemory = (gridSize^3) * 3 * 8;
    % Total edges: 3*n^2*(n-1), each with 2 vertex indices
    fullEdgesMemory = 3 * (gridSize^2) * (gridSize-1) * 2 * 8;
    fullTotal = fullVerticesMemory + fullEdgesMemory;

    % Calculate reduction factor
    reductionFactor = fullTotal / separableTotal;

    printLine('%8d  |%19.2f |%15.2f |%16.1f\n', ...
            gridSize, separableTotal/(1024*1024), fullTotal/(1024*1024), reductionFactor);
end

%% Performance Visualization Demo

% Create different sized grids to demonstrate performance characteristics
performanceGridSizes = [5, 10, 15];
nPerformanceTests = length(performanceGridSizes);

for iTest = 1:nPerformanceTests
    gridSize = performanceGridSizes(iTest);

    % Create separable graph
    verticesPerf = {linspace(0, 1, gridSize), ...
                    linspace(0, 1, gridSize), ...
                    linspace(0, 1, gridSize)};
    edgesPerf = cell(1, 3);
    for iDim = 1:3
        edgesPerf{iDim} = [(1:gridSize-1)', (2:gridSize)'];
    end

    separableGraphPerf = mdemat.data.mesh.SeparableGraph(verticesPerf, edgesPerf);

    if options.plot
        % Plot in figure
        mdemat.utils.visual.createFigure(name=sprintf('SeparableGraph %d x %d x %d',gridSize,gridSize,gridSize),makeCurrent=true);
        plot(separableGraphPerf, ...
            'vertexSize', max(5, 30-gridSize), ...
            'edgeWidth', max(0.5, 2-gridSize/10));
        title(sprintf('%dx%dx%d Grid\n%d vertices, %d edges', ...
              gridSize, gridSize, gridSize, ...
              separableGraphPerf.NTotalVertices, ...
              separableGraphPerf.NTotalEdges));

        if iTest == 1
            view(45, 30);
        elseif iTest == 2
            view(60, 25);
        else
            view(30, 40);
        end
    end

end

%% Non-Uniform Grid Demonstration

% Create separable graph with non-uniform spacing
verticesNonUniform = {[0, 0.1, 0.5, 1.2, 2.5, 4.0], ...
                      [0, 0.3, 1.0, 2.0], ...
                      [0, 1.5, 3.0]};

% Generate connectivity maintaining separable structure
edgesNonUniform = cell(1, 3);
edgesNonUniform{1} = [(1:5)', (2:6)'];  % 5 edges in first dimension
edgesNonUniform{2} = [(1:3)', (2:4)'];  % 3 edges in second dimension
edgesNonUniform{3} = [1, 2; 2, 3];      % 2 edges in third dimension

separableGraphNonUniform = mdemat.data.mesh.SeparableGraph(verticesNonUniform, edgesNonUniform);

if options.plot
    mdemat.utils.visual.createFigure(name='Non-Uniform SeparableGraph', makeCurrent=true);
    plot(separableGraphNonUniform, ...
        'vertexColor', [0.8, 0.2, 0.6], ...
        'vertexSize', 60, ...
        'edgeColor', [0.2, 0.2, 0.8], ...
        'edgeWidth', 2);
    title('SeparableGraph with Non-Uniform Vertex Spacing');
    view(50, 25);

end

%% Comparison with Different Visualization Techniques

% Create moderately sized graph for visualization comparison
nVerticesComparison = 8;
verticesComparison = {linspace(0, 2, nVerticesComparison), ...
                      linspace(0, 2, nVerticesComparison), ...
                      linspace(0, 2, nVerticesComparison)};
edgesComparison = cell(1, 3);
for iDim = 1:3
    edgesComparison{iDim} = [(1:nVerticesComparison-1)', (2:nVerticesComparison)'];
end
separableGraphComparison = mdemat.data.mesh.SeparableGraph(verticesComparison, edgesComparison);

if options.plot

    % Standard visualization
    mdemat.utils.visual.createFigure(name='Standard SeparableGraph',makeCurrent=true);
    plot(separableGraphComparison);
    title('Standard Visualization');
    view(45, 30);

    % Vertices only
    mdemat.utils.visual.createFigure(name='SeparableGraph Vertices',makeCurrent=true);
    plot(separableGraphComparison, ...
        'edgeColor', 'none', ...
        'vertexSize', 40);
    title('Vertices Only');
    view(45, 30);

    % Edges only
    mdemat.utils.visual.createFigure(name='SeparableGraph Edges',makeCurrent=true);
    plot(separableGraphComparison, ...
        'vertexColor', 'none', ...
        'edgeWidth', 2);
    title('Edges Only');
    view(45, 30);

    % Custom styling
    mdemat.utils.visual.createFigure(name='Custom SeparableGraph',makeCurrent=true);
    plot(separableGraphComparison, ...
        'vertexColor', [1, 0.5, 0], ...
        'vertexSize', 25, ...
        'edgeColor', [0, 0.5, 1], ...
        'edgeWidth', 1.5);
    title('Custom Styling');
    view(45, 30);

end

%% Summary and Recommendations

printLine('\n=== SeparableGraph Advantages Summary ===\n');
printLine('1. Memory Efficiency:\n');
printLine('   - Scales as O(sum of factor sizes) vs O(product)\n');
printLine('   - Significant savings for structured grids\n');
printLine('   - Example: %dx%dx%d grid uses %.1fx less memory\n', ...
        nVerticesMedium, nVerticesMedium, nVerticesMedium, memoryReductionFactor);

printLine('\n2. Computational Benefits:\n');
printLine('   - Direct tensor-product operations\n');
printLine('   - No need to store full vertex/edge arrays\n');
printLine('   - Efficient subsampling for visualization\n');

printLine('\n3. Recommended Use Cases:\n');
printLine('   - Structured grids and meshes\n');
printLine('   - High-dimensional tensor-product domains\n');
printLine('   - Large-scale problems with separable structure\n');

printLine('\n4. Visualization Features:\n');
printLine('   - Automatic subsampling for large graphs\n');
printLine('   - Projection for high-dimensional cases\n');
printLine('   - Memory-efficient rendering\n');

printLine('\n=== Performance Notes ===\n');
printLine('- Use SeparableGraph for structured, tensor-product grids\n');
printLine('- Use regular Graph for irregular connectivity\n');
printLine('- Consider subsampling for visualization of large grids\n');
printLine('- Project high-dimensional graphs to 3D or lower\n\n');
result = struct('schemaVersion', 1, 'line', separableGraph1D, 'grid', separableGraph2D, ...
    'cube', separableGraph3D, 'projected', separableGraph4D, ...
    'separableVerticesBytes', separableVerticesInfo.bytes, ...
    'separableEdgesBytes', separableEdgesInfo.bytes, ...
    'fullVerticesBytes', fullVerticesInfo.bytes, 'fullEdgesBytes', fullEdgesInfo.bytes);

tables=struct('Memory',table(["Separable";"Full"], ...
    [separableVerticesInfo.bytes;fullVerticesInfo.bytes], ...
    [separableEdgesInfo.bytes;fullEdgesInfo.bytes], ...
    'VariableNames',{'Representation','VertexBytes','EdgeBytes'}));
tables.Memory.Properties.UserData=struct('GridVerticesPerAxis',nVerticesMedium, ...
    'Scope','Measured explicit vertex/edge data; object overhead excluded');
result=finishGeometryStudy(result,tables,options,mfilename,toc(studyClock),study);

end

function printMessage(enabled,varargin)
if enabled,fprintf(varargin{:});end
end
