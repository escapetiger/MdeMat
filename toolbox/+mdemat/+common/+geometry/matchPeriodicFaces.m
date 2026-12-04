function record = matchPeriodicFaces(mesh, bounds, tolerance, options)
%MATCHPERIODICFACES Match translated boundary faces of a simplicial mesh.
%   R=matchPeriodicFaces(M,BOUNDS,TOL) searches shifts k.*L, where each
%   k_j is -1, 0 or 1, k is nonzero and L=upper-lower. A vertex matches
%   only within Euclidean distance TOL. Every face pair must be reversible
%   and one-to-one. BOUNDS contains alternating lower/upper endpoints.
%   Omitted TOL is a scale-aware roundoff tolerance. This function does not
%   mutate M; M.setPeriodicity(R) separately validates and commits the data.
arguments
    mesh (1, 1) mdemat.data.mesh.Triangulation
    bounds {mustBeNumeric, mustBeReal, mustBeFinite}
    tolerance = []
    options.MaxCandidateChecks (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2e7
end
assert(numel(bounds) == 2*mesh.NDims, ...
    'mdemat:geometry:matchPeriodicFaces:InvalidPeriodicity', ...
    'Finite alternating bounds must contain one pair per coordinate.');
bounds = reshape(double(bounds), 2, []);
periods = diff(bounds, 1, 1);
assert(all(isfinite(periods) & periods > 0), ...
    'mdemat:geometry:matchPeriodicFaces:InvalidPeriodicity', ...
    'Period lengths must be finite and positive.');
if isempty(tolerance)
    tolerance = 64*eps(max(abs(bounds), [], 'all')) + 64*eps(max(periods));
end
assert(isnumeric(tolerance) && isreal(tolerance) && isscalar(tolerance) && ...
    isfinite(tolerance) && tolerance > 0 && tolerance < min(periods)/4, ...
    'mdemat:geometry:matchPeriodicFaces:InvalidPeriodicity', ...
    'A resolving finite positive tolerance is required.');
assert(3^mesh.NDims * max(mesh.NVertices, mesh.NFaces) <= 2e7, ...
    'mdemat:geometry:matchPeriodicFaces:Capacity', ...
    'Periodic matching exceeds the explicit topology budget.');
factors = repmat({-1:1}, 1, mesh.NDims);
[factors{:}] = ndgrid(factors{:});
shifts = cell2mat(cellfun(@(x) x(:), factors, UniformOutput=false));
shifts = shifts(any(shifts ~= 0, 2), :) .* periods;
vertexMaps = cell(1, size(shifts, 1));
faceMap = sparse(mesh.NFaces, mesh.NFaces);
vertices = mesh.Vertices;
diversity=arrayfun(@(d)numel(unique(vertices(:,d))),1:mesh.NDims);
[~,searchAxis]=max(diversity);
[firstCoordinate,permutation]=sort(vertices(:,searchAxis));
lowerBounds=min(vertices,[],1);upperBounds=max(vertices,[],1);
candidateChecks=0;
faces = mesh.Faces;
boundary = mesh.Boundary;
for shift = 1:size(shifts, 1)
    pairs = zeros(mesh.NVertices, 2);
    count = 0;
    for vertex = 1:mesh.NVertices
        target = vertices(vertex, :) + shifts(shift, :);
        if any(target<lowerBounds-tolerance | target>upperBounds+tolerance),continue;end
        % A sorted first-coordinate candidate index avoids an all-vertex
        % distance scan for every translated point. Euclidean uniqueness is
        % still checked on the exact candidate coordinates.
        lower=lowerBound(firstCoordinate,target(searchAxis)-tolerance);
        upper=lowerBound(firstCoordinate,target(searchAxis)+tolerance,true)-1;
        candidates=permutation(lower:upper);
        candidateChecks=candidateChecks+numel(candidates);
        assert(candidateChecks<=options.MaxCandidateChecks, ...
            'mdemat:geometry:matchPeriodicFaces:Capacity','Periodic matching exceeded its candidate-check budget.');
        matches=candidates(vecnorm(vertices(candidates,:)-target,2,2)<=tolerance);
        assert(numel(matches) <= 1, ...
            'mdemat:geometry:matchPeriodicFaces:AmbiguousPeriodicity', ...
            'A periodic vertex match is not unique.');
        if ~isempty(matches)
            count = count+1;
            pairs(count, :) = [vertex, matches];
        end
    end
    pairs = pairs(1:count, :);
    table = sparse(pairs(:, 1), pairs(:, 2), 1, mesh.NVertices, mesh.NVertices);
    assert(all(sum(table, 1) <= 1), ...
        'mdemat:geometry:matchPeriodicFaces:AmbiguousPeriodicity', ...
        'A periodic vertex translation must be injective.');
    vertexMaps{shift} = table;
    map = zeros(mesh.NVertices, 1);
    map(pairs(:, 1)) = pairs(:, 2);
    mapped = map(faces(boundary, :));
    valid = all(mapped > 0, 2);
    [exists, partner] = ismember(sort(mapped(valid, :), 2), faces, 'rows');
    source = boundary(valid);
    source = source(exists);
    partner = partner(exists);
    assert(all(ismember(partner, boundary)) && all(partner ~= source), ...
        'mdemat:geometry:matchPeriodicFaces:InvalidPeriodicity', ...
        'Periodic face partners must be distinct boundary faces.');
    faceMap = faceMap + sparse(source, partner, 1, mesh.NFaces, mesh.NFaces);
end

faceMap = spones(faceMap);
assert(isequal(faceMap, faceMap.') && all(sum(faceMap, 2) <= 1), ...
    'mdemat:geometry:matchPeriodicFaces:AmbiguousPeriodicity', ...
    'Periodic face pairing must be one-to-one and reversible.');
record = struct('Version', 1, 'Bounds', bounds(:), 'Tolerance', double(tolerance), ...
    'VertexMaps', {vertexMaps}, 'FaceMap', faceMap);
end

function index=lowerBound(values,target,strict)
if nargin<3,strict=false;end
left=1;right=numel(values)+1;
while left<right
    middle=floor((left+right)/2);
    if values(middle)<target || strict && values(middle)==target
        left=middle+1;
    else
        right=middle;
    end
end
index=left;
end
