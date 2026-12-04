function result = distMeshExample(options)
%EX04_NONUNIFORM_TRIMESH Generate and inspect a bundled DistMesh circle mesh.
%   R = distMeshExample(elementSize=0.25, plot=false, meshSeed=0)
%   returns original/refined triangulations, physical area and mesh quality.
%   The complete default study uses elementSize=0.1 and does not create visible figures.
%   Upstream progress rendering uses an owned figure. Headless mode hides and
%   deletes it; path, RNG and the caller current figure are restored on errors.
arguments
    options.elementSize (1, 1) double {mustBeFinite, mustBePositive} = 0.1
    options.meshType (1,1) string {mustBeMember(options.meshType,"unstructured")} = "unstructured"
    options.plot (1, 1) logical = false
    options.verbose (1,1) logical = false
    options.smoke (1,1) logical = false
    options.outputDirectory (1,1) string = ""
    options.overwrite (1,1) logical = false
    options.research (1,1) struct = struct()
    options.meshSeed (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative, ...
        mustBeLessThanOrEqual(options.meshSeed, 4294967295)} = 0
end
[options,study]=resolveGeometryStudy(options,struct('ElementSize',options.elementSize));
options.elementSize=study.ElementSize;
studyClock=tic;
printLine=@(varargin) printMessage(options.verbose,varargin{:});
originalPath = path;
originalRng = rng;
originalFigure = get(groot, 'CurrentFigure');
restoreCaller = onCleanup(@() restoreContext(originalPath, originalRng, originalFigure));
vendorRoot = fullfile(mdemat.utils.environment.toolboxRoot(), 'third_party', 'distmesh', 'src');
if ~isfolder(vendorRoot)
    vendorRoot = fullfile(fileparts(mdemat.utils.environment.toolboxRoot()), 'third_party', 'distmesh', 'src');
end
if ~isfile(fullfile(vendorRoot, 'distmesh2d.m'))
    error('mdemat:examples:DistMeshUnavailable', 'The bundled DistMesh source is missing.');
end
addpath(vendorRoot, '-begin');
rng(options.meshSeed, 'twister');
visibility = 'off';
if options.plot, visibility = get(groot, 'DefaultFigureVisible'); end
progress = mdemat.utils.visual.createFigure(name='DistMesh Mesh Generation', ...
    visible=visibility, ...
    makeCurrent=true);
if ~options.plot
    closeProgress = onCleanup(@() deleteOwned(progress));
end

printLine('Starting DistMesh Triangulation Example...\n');

%% Define domain and mesh parameters
printLine('Defining domain and mesh parameters...\n');

% Circle domain parameters
radius = 1.0;
center = [0.0, 0.0];
elementSize = options.elementSize;

% Define distance function for circle
distanceFunction = @(p) dcircle(p, center(1), center(2), radius);

% Define boundary constraints (none for simple circle)
boundaryConstraints = [];

% Initial point distribution for better mesh quality
boundingBox = [-radius, -radius; radius, radius];

%% Generate mesh using distmesh
printLine('Generating mesh using ..\n');

[meshVertices, meshElements] = distmesh2d(distanceFunction, ...
    @huniform, elementSize, boundingBox, boundaryConstraints);

printLine('Mesh generation completed successfully.\n');
printLine('Generated %d vertices and %d elements.\n', ...
    size(meshVertices, 1), size(meshElements, 1));

%% Create Triangulation object
printLine('Creating Triangulation object...\n');

% Create Triangulation from distmesh output
simplexMesh = mdemat.data.mesh.Triangulation(meshVertices, meshElements);

printLine('Triangulation created successfully.\n');
printLine('Mesh properties:\n');
printLine('  Dimensions: %d\n', simplexMesh.NDims);
printLine('  Vertices: %d\n', simplexMesh.NVertices);
printLine('  Elements: %d\n', simplexMesh.NElements);
printLine('  Faces: %d\n', simplexMesh.NFaces);
printLine('  Boundary faces: %d\n', simplexMesh.NBoundaryFaces);

%% Visualize the original mesh
if options.plot
    printLine('Visualizing the original mesh...\n');

    % Draw through the mesh method
    % Create figure for original mesh

    % Plot original mesh with different views
    mdemat.utils.visual.createFigure(name='Original Mesh: Elements and Boundary',makeCurrent=true);
    plot(simplexMesh, 'showElements', true, 'elementColor', 'cyan', ...
        'showBoundary', true, 'boundaryColor', 'red', 'Alpha', 0.3);
    title('Original Mesh: Elements and Boundary');

    mdemat.utils.visual.createFigure(name='Original Mesh: Vertices and Edges',makeCurrent=true);
    plot(simplexMesh, 'showVertices', true, 'vertexColor', 'blue', ...
        'showEdges', true, 'edgeColor', 'black', 'vertexSize', 25);
    title('Original Mesh: Vertices and Edges');

    mdemat.utils.visual.createFigure(name='Original Mesh: Faces and Boundary',makeCurrent=true);
    plot(simplexMesh, 'showFaces', true, 'faceColor', 'yellow', ...
        'showBoundary', true, 'boundaryColor', 'red', 'Alpha', 0.4);
    title('Original Mesh: Faces and Boundary');

    mdemat.utils.visual.createFigure(name='Original Mesh: Combined View',makeCurrent=true);
    plot(simplexMesh, 'showElements', true, 'elementColor', 'green', ...
        'showVertices', true, 'vertexColor', 'red', 'vertexSize', 30, ...
        'Alpha', 0.5);
    title('Original Mesh: Combined View');

end

%% Demonstrate mesh refinement
printLine('Demonstrating mesh refinement...\n');

% Refine the mesh once
refinedMesh = mdemat.common.geometry.refineMesh(simplexMesh, 1);

printLine('Mesh refinement completed.\n');
printLine('Refined mesh properties:\n');
printLine('  Vertices: %d (was %d)\n', refinedMesh.NVertices, simplexMesh.NVertices);
printLine('  Elements: %d (was %d)\n', refinedMesh.NElements, simplexMesh.NElements);
printLine('  Faces: %d (was %d)\n', refinedMesh.NFaces, simplexMesh.NFaces);

if options.plot
    % Create figure for refined mesh comparison

    % Plot original mesh
    mdemat.utils.visual.createFigure(name='Original Mesh before Refinement',makeCurrent=true);
    plot(simplexMesh, 'showElements', true, 'elementColor', 'cyan', ...
        'showBoundary', true, 'boundaryColor', 'red', 'Alpha', 0.3);
    title(sprintf('Original Mesh (%d elements)', simplexMesh.NElements));

    % Plot refined mesh
    mdemat.utils.visual.createFigure(name='Refined Mesh',makeCurrent=true);
    plot(refinedMesh, 'showElements', true, 'elementColor', 'blue', ...
        'showBoundary', true, 'boundaryColor', 'red', 'Alpha', 0.3);
    title(sprintf('Refined Mesh (%d elements)', refinedMesh.NElements));

end

%% Demonstrate coordinate transformation
printLine('Demonstrating coordinate transformation...\n');

% Define reference points in Cartesian coordinates
nTestPoints = 4;
referencePoints = [0.5 0 0.5 1/3; 0 0.5 0.5 1/3];

% Select a few elements for transformation
targetElements = 1:min(3, simplexMesh.NElements);

% Transform reference points to physical coordinates
physicalPoints = simplexMesh.collocate(referencePoints, targetElements);

printLine('Coordinate transformation completed.\n');
printLine('Transformed %d reference points for %d elements.\n', ...
    nTestPoints, length(targetElements));

if options.plot
    % Visualize the transformation
    mdemat.utils.visual.createFigure(name='Coordinate Transformation Demo', ...
        size=[600, 500], ...
        makeCurrent=true);

    % Plot mesh
    plot(simplexMesh, 'showElements', true, 'elementColor', 'yellow', ...
        'showBoundary', true, 'boundaryColor', 'black', 'Alpha', 0.2);
    hold on;

    % Highlight target elements
    for iElement = targetElements
        elementVertices = simplexMesh.Vertices(simplexMesh.Elements(iElement, :), :);
        fill(elementVertices(:, 1), elementVertices(:, 2), 'yellow', ...
            'FaceAlpha', 0.5, 'edgeColor', 'red', 'LineWidth', 2);
    end

    % Plot transformed points
    nTargetElements = length(targetElements);
    reshapedPoints = reshape(physicalPoints, simplexMesh.NDims, nTestPoints, nTargetElements);

    for iElement = 1:nTargetElements
        elementPoints = reshapedPoints(:, :, iElement);
        scatter(elementPoints(1, :), elementPoints(2, :), 10, 'g', ...
            'filled', 'MarkeredgeColor', 'black');
    end

    title('Coordinate Transformation: Reference to Physical');
    legend('Mesh Elements', 'Target Elements', 'Transformed Points', ...
        'Location', 'best');

end

%% Display mesh quality information
printLine('Analyzing mesh quality...\n');

meshQuality = analyzeMeshQuality(simplexMesh);

printLine('Mesh Quality Analysis:\n');
printLine('  Average element area: %.6f\n', meshQuality.avgArea);
printLine('  Min element area: %.6f\n', meshQuality.minArea);
printLine('  Max element area: %.6f\n', meshQuality.maxArea);
printLine('  Area ratio (max/min): %.2f\n', meshQuality.areaRatio);
printLine('  Average element quality: %.4f\n', meshQuality.avgQuality);
printLine('  Min element quality: %.4f\n', meshQuality.minQuality);

result = struct('schemaVersion', 1, 'mesh', simplexMesh, 'refined', refinedMesh, ...
    'physicalArea', sum(simplexMesh.computeElementJacobianDeterminants())/2, ...
    'quality', meshQuality, 'elementSize', elementSize, 'seed', options.meshSeed, ...
    'referencePoints', referencePoints, 'physicalPoints', physicalPoints, ...
    'targetElements', targetElements);
printLine('DistMesh Triangulation Example completed successfully!\n');
tables=struct('MeshQuality',table(simplexMesh.NVertices,simplexMesh.NElements, ...
    result.physicalArea,meshQuality.minQuality,meshQuality.avgQuality, ...
    'VariableNames',{'Vertices','Elements','PhysicalArea','MinimumQuality','MeanQuality'}));
tables.MeshQuality.Properties.UserData=struct('ElementSize',elementSize,'Seed',options.meshSeed, ...
    'AreaDefinition','sum(abs(det J_K))/2','QualityDefinition','2*inradius/circumradius');
result=finishGeometryStudy(result,tables,options,mfilename,toc(studyClock),study);

end

function quality = analyzeMeshQuality(mesh)
% ANALYZEMESHQUALITY Compute basic mesh quality metrics.
%
%   quality = analyzeMeshQuality(mesh) computes various quality metrics
%   for a triangular mesh including element areas and shape quality.

nElements = mesh.NElements;
areas = zeros(nElements, 1);
qualities = zeros(nElements, 1);

vertices = mesh.Vertices;
elements = mesh.Elements;

for iElement = 1:nElements
    % Get element vertices
    elementVertices = vertices(elements(iElement, :), :);

    if size(elementVertices, 1) == 3
        % Triangle area using cross product
        v1 = elementVertices(2, :) - elementVertices(1, :);
        v2 = elementVertices(3, :) - elementVertices(1, :);
        area = 0.5 * abs(v1(1)*v2(2) - v1(2)*v2(1));
        areas(iElement) = area;

        % Triangle quality (ratio of inscribed to circumscribed circle radii)
        % Higher values indicate better quality (equilateral triangle = 1)
        sideLength1 = norm(elementVertices(2, :) - elementVertices(1, :));
        sideLength2 = norm(elementVertices(3, :) - elementVertices(2, :));
        sideLength3 = norm(elementVertices(1, :) - elementVertices(3, :));

        semiPerimeter = (sideLength1 + sideLength2 + sideLength3) / 2;

        if semiPerimeter > 0 && area > 0
            inRadius = area / semiPerimeter;
            circumRadius = (sideLength1 * sideLength2 * sideLength3) / (4 * area);
            qualities(iElement) = 2 * inRadius / circumRadius;
        else
            qualities(iElement) = 0;
        end
    end
end

% Remove zero entries
validAreas = areas(areas > 0);
validQualities = qualities(qualities > 0);

quality.avgArea = mean(validAreas);
quality.minArea = min(validAreas);
quality.maxArea = max(validAreas);
quality.areaRatio = quality.maxArea / quality.minArea;
quality.avgQuality = mean(validQualities);
quality.minQuality = min(validQualities);
end
function restoreContext(originalPath, originalRng, originalFigure)
path(originalPath);
rng(originalRng);
if isempty(originalFigure) || isgraphics(originalFigure, 'figure')
    set(groot, 'CurrentFigure', originalFigure);
end
end

function deleteOwned(figureHandle)
if isgraphics(figureHandle, 'figure'), delete(figureHandle); end
end

function printMessage(enabled,varargin)
if enabled,fprintf(varargin{:});end
end
