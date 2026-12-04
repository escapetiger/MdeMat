classdef Triangulation < mdemat.data.mesh.Mesh
    % TRIANGULATION Immutable full-dimensional simplicial mesh.
    %   Vertices are nv-by-d; Elements are ne-by-(d+1). Reference vertices
    %   are {0,e1,...,ed}. Local face i omits vertex i. Global face order
    %   uses stable enumeration to preserve numeric-file identity.
    properties (SetAccess = private)
        Vertices
        Elements
        Faces
        Boundary
        FaceToElementTable
        VertexToVertexTables = {}
        FaceToFaceTable
        LocalFaces
        Periodicity = struct('Bounds', [], 'Tolerance', [])
    end
    properties (Access = private)
        Jacobians
        Determinants
        InverseJacobians = []
        NormalCache = {}
        FaceScaleCache = {}
        ElementFaces
    end
    properties (Dependent)
        NDims
        NVertices
        NElements
        NVerticesPerElement
        NFaces
        NVerticesPerFace
        NBoundaryFaces
        BBox
    end
    methods

        function obj = Triangulation(vertices, elements)
            assert(isfloat(vertices) && isreal(vertices) && ismatrix(vertices) && ...
                   ~isempty(vertices) && size(vertices, 2) >= 1 && all(isfinite(vertices), 'all'), ...
                   'mdemat:data:mesh:Triangulation:InvalidVertices', 'Vertices require finite real nv-by-d shape.');
            d = size(vertices, 2);
            assert(isnumeric(elements) && isreal(elements) && ismatrix(elements) && ...
                   ~isempty(elements) && size(elements, 2) == d + 1 && all(isfinite(elements), 'all') && ...
                   all(elements == fix(elements), 'all') && all(elements >= 1 & elements <= size(vertices, 1), 'all') && ...
                   all(all(diff(sort(elements, 2), 1, 2) > 0)), ...
                   'mdemat:data:mesh:Triangulation:InvalidElements', 'Require distinct valid vertex IDs for each simplex.');
            assert(size(unique(sort(elements, 2), 'rows'), 1) == size(elements, 1), ...
                   'mdemat:data:mesh:Triangulation:DuplicateElements', 'Duplicate simplices are not supported.');
            obj.Vertices = double(vertices);
            obj.Elements = double(elements);
            obj.LocalFaces = zeros(d + 1, d);
            for face = 1:d + 1
                obj.LocalFaces(face, :) = [1:face - 1, face + 1:d + 1];
            end
            obj.Jacobians = zeros(d, d, obj.NElements);
            obj.Determinants = zeros(obj.NElements, 1);
            for e = 1:obj.NElements
                v = obj.Vertices(obj.Elements(e, :), :).';
                j = v(:, 2:end) - v(:, 1);
                assert(all(isfinite(j), 'all') && rcond(j) > 64 * eps, ...
                       'mdemat:data:mesh:Triangulation:DegenerateElement', 'Degenerate or unresolved simplex.');
                determinant = det(j);
                assert(isfinite(determinant) && determinant ~= 0, ...
                       'mdemat:data:mesh:Triangulation:DegenerateElement', 'Element determinant must be finite and nonzero.');
                if determinant < 0
                    obj.Elements(e, [end - 1, end]) = obj.Elements(e, [end, end - 1]);
                    v = obj.Vertices(obj.Elements(e, :), :).';
                    j = v(:, 2:end) - v(:, 1);
                    determinant = -determinant;
                end
                obj.Jacobians(:, :, e) = j;
                obj.Determinants(e) = determinant;
            end
            raw = zeros(obj.NElements * (d + 1), d);
            order = d + 1:-1:1;
            for e = 1:obj.NElements
                ids = obj.Elements(e, :);
                raw((e - 1) * (d + 1) + (1:d + 1), :) = sort(ids(obj.LocalFaces(order, :)), 2);
            end
            [obj.Faces, ~, indices] = unique(raw, 'rows', 'stable');
            counts = accumarray(indices, 1);
            assert(all(counts <= 2), 'mdemat:data:mesh:Triangulation:Nonmanifold', 'A face may belong to at most two simplices.');
            labels = repmat(order.', obj.NElements, 1);
            columns = repelem((1:obj.NElements).', d + 1);
            obj.FaceToElementTable = sparse(indices, columns, labels, obj.NFaces, obj.NElements);
            obj.ElementFaces = zeros(obj.NElements, d + 1);
            for k = 1:numel(indices)
                obj.ElementFaces(columns(k), labels(k)) = indices(k);
            end
            obj.Boundary = find(counts == 1);
            obj.FaceToFaceTable = sparse(obj.NFaces, obj.NFaces);
        end

        function d = get.NDims(obj)
            d = size(obj.Vertices, 2);
        end

        function n = get.NVertices(obj)
            n = size(obj.Vertices, 1);
        end

        function n = get.NElements(obj)
            n = size(obj.Elements, 1);
        end

        function n = get.NVerticesPerElement(obj)
            n = size(obj.Elements, 2);
        end

        function n = get.NFaces(obj)
            n = size(obj.Faces, 1);
        end

        function n = get.NVerticesPerFace(obj)
            n = obj.NDims;
        end

        function n = get.NBoundaryFaces(obj)
            n = numel(obj.Boundary);
        end

        function box = get.BBox(obj)
            box = reshape([min(obj.Vertices, [], 1); max(obj.Vertices, [], 1)], [], 1);
        end

        function v = findElementVertices(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            e = obj.Elements(ids, :).';
            v = permute(reshape(obj.Vertices(e(:), :), obj.NDims + 1, [], obj.NDims), [3, 1, 2]);
        end

        function graph = graphify(obj)
            pairs = nchoosek(1:obj.NDims + 1, 2);
            edges = zeros(size(pairs, 1) * obj.NElements, 2);
            for k = 1:size(pairs, 1)
                edges((k - 1) * obj.NElements + (1:obj.NElements), :) = obj.Elements(:, pairs(k, :));
            end
            graph = mdemat.data.mesh.Graph(obj.Vertices, unique(sort(edges, 2), 'rows', 'stable'));
        end

        function y = collocate(obj, x, ids)
            if nargin < 3
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            assert(isfloat(x) && isreal(x) && size(x, 1) == obj.NDims && all(isfinite(x), 'all'), ...
                   'mdemat:data:mesh:Triangulation:InvalidPoints', 'Reference coordinates require finite real single/double d-by-N shape.');
            x = double(reshape(x, obj.NDims, []));
            origins = reshape(obj.Vertices(obj.Elements(ids, 1), :).', obj.NDims, 1, []);
            y = pagemtimes(obj.Jacobians(:, :, ids), x) + origins;
            y = reshape(y, obj.NDims, []);
        end

        function h = computeMeasure(obj)
            % The minimum is unchanged by duplicate local edge occurrences.
            % Do not allocate and sort the complete unique edge graph merely
            % to obtain this scalar geometric scale.
            h = Inf;
            for first = 1:obj.NDims
                for second = first + 1:obj.NDims + 1
                    delta = obj.Vertices(obj.Elements(:, first), :) - ...
                        obj.Vertices(obj.Elements(:, second), :);
                    h = min(h, min(vecnorm(delta, 2, 2)));
                end
            end
        end

        function j = computeElementJacobians(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            j = obj.Jacobians(:, :, ids);
        end

        function determinant = computeElementJacobianDeterminants(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            determinant = obj.Determinants(ids);
        end

        function j = computeElementInverseJacobians(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            if isempty(obj.InverseJacobians)
                obj.InverseJacobians = zeros(size(obj.Jacobians));
                for e = 1:obj.NElements
                    obj.InverseJacobians(:, :, e) = obj.Jacobians(:, :, e) \ eye(obj.NDims);
                end
            end
            j = obj.InverseJacobians(:, :, ids);
        end

        function normal = computeOutwardNormals(obj, ids, face)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            if isempty(obj.NormalCache)
                inverse = obj.computeElementInverseJacobians();
                reference = [ones(obj.NDims, 1), -eye(obj.NDims)];
                obj.NormalCache = cell(1, obj.NDims + 1);
                for f = 1:obj.NDims + 1
                    n = reshape(pagemtimes(permute(inverse, [2, 1, 3]), reference(:, f)), obj.NDims, []);
                    obj.NormalCache{f} = n ./ vecnorm(n, 2, 1);
                end
            end
            normal = obj.NormalCache{face}(:, ids);
        end

        function scale = computeFaceJacobianDeterminants(obj, ids, face)
            % Surface mapping multiplier relative to embedded reference face
            % measure. Unit simplex maps therefore return one on EVERY face.
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            if isempty(obj.FaceScaleCache)
                inverse = obj.computeElementInverseJacobians();
                reference = [ones(obj.NDims, 1), -eye(obj.NDims)];
                obj.FaceScaleCache = cell(1, obj.NDims + 1);
                for f = 1:obj.NDims + 1
                    n = reference(:, f);
                    mapped = reshape(pagemtimes(permute(inverse, [2, 1, 3]), n), obj.NDims, []);
                    obj.FaceScaleCache{f} = obj.Determinants .* vecnorm(mapped, 2, 1).' / norm(n);
                end
            end
            scale = obj.FaceScaleCache{face}(ids);
        end

        function ids = getInternalElements(obj)
            ids = find(~any(obj.FaceToElementTable(obj.Boundary, :), 1)).';
        end

        function ids = getBoundaryElements(obj, face)
            if nargin < 2
                ids = find(any(obj.FaceToElementTable(obj.Boundary, :), 1)).';
            else
                ids = obj.findBoundaryElements((1:obj.NElements).', face);
            end
        end

        function ids = findInternalElements(obj, ids, face)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            ids = ids(~ismember(obj.ElementFaces(ids, face), obj.Boundary));
        end

        function ids = findBoundaryElements(obj, ids, face)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            ids = ids(ismember(obj.ElementFaces(ids, face), obj.Boundary));
        end

        function [neighbor, otherFace] = findNeighborElements(obj, ids, face, padding)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            if nargin < 4
                padding = 'empty';
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            assert(ismember(string(padding), ["wrap", "empty"]), ...
                   'mdemat:data:mesh:Triangulation:InvalidBoundary', 'Use topology padding wrap or empty.');
            neighbor = zeros(numel(ids), 1);
            otherFace = neighbor;
            for k = 1:numel(ids)
                globalFace = obj.ElementFaces(ids(k), face);
                originalFace = globalFace;
                if strcmp(padding, 'wrap')
                    partner = find(obj.FaceToFaceTable(globalFace, :));
                    if ~isempty(partner)
                        globalFace = partner;
                    end
                end
                row = obj.FaceToElementTable(globalFace, :);
                if globalFace == originalFace
                    row(ids(k)) = 0;
                end
                [elements, ~, labels] = find(row.');
                if ~isempty(elements)
                    neighbor(k) = elements;
                    otherFace(k) = labels;
                end
            end
        end

        function obj = setPeriodicity(obj, record)
            %SETPERIODICITY Validate and commit a numeric matching result.
            %   Matching belongs to common.geometry.matchPeriodicFaces. This
            %   data boundary checks lattice, incidence and geometry without
            %   searching for new matches. Bounds/Tolerance retain the input
            %   definition required when an algorithm constructs a new mesh.
            expected = {'Version'; 'Bounds'; 'Tolerance'; 'VertexMaps'; 'FaceMap'};
            valid = isstruct(record) && isscalar(record) && ...
                isequal(sort(fieldnames(record)), sort(expected)) && isequal(record.Version, 1);
            assert(valid, 'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                'Supply a versioned numeric periodic matching record.');
            bounds = record.Bounds;
            tolerance = record.Tolerance;
            assert(isnumeric(bounds) && isreal(bounds) && numel(bounds) == 2*obj.NDims && ...
                all(isfinite(bounds), 'all'), ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                'Finite alternating periodic bounds are required.');
            bounds = reshape(double(bounds), 2, []);
            periods = diff(bounds, 1, 1);
            assert(all(isfinite(periods) & periods > 0) && isnumeric(tolerance) && ...
                isreal(tolerance) && isscalar(tolerance) && isfinite(tolerance) && ...
                tolerance > 0 && tolerance < min(periods)/4, ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                'Period lengths and a resolving positive tolerance are required.');
            obj.validatePeriodicity(record.VertexMaps, record.FaceMap, obj.Boundary, tolerance);
            for k = 1:numel(record.VertexMaps)
                [source, target] = find(record.VertexMaps{k});
                if isempty(source), continue; end
                shifts = obj.Vertices(target, :) - obj.Vertices(source, :);
                multiplier = round(shifts(1, :)./periods);
                assert(all(abs(multiplier) <= 1) && any(multiplier ~= 0) && ...
                    all(vecnorm(shifts - multiplier.*periods, 2, 2) <= tolerance), ...
                    'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                    'Vertex translations must agree with the supplied period lattice.');
            end
            % All candidate checks precede mutation of a handle workspace.
            obj.VertexToVertexTables = reshape(record.VertexMaps, 1, []);
            obj.FaceToFaceTable = sparse(record.FaceMap);
            obj.Periodicity = struct('Bounds', bounds(:), 'Tolerance', double(tolerance));
        end

        function restorePeriodicity(obj, vertexTables, faceTable, boundary)
            %RESTOREPERIODICITY Read valid v1 maps with an unknown definition.
            %   Stored neighbors remain usable. An owner must supply an
            %   explicit compatible definition before refining such a mesh.
            scale = max(abs(obj.Vertices), [], 'all');
            span = max(diff(reshape(obj.BBox, 2, []), 1, 1));
            tolerance = 128*eps(scale) + 128*eps(span);
            obj.validatePeriodicity(vertexTables, faceTable, boundary, tolerance);
            obj.VertexToVertexTables = reshape(vertexTables, 1, []);
            obj.FaceToFaceTable = sparse(faceTable);
            obj.Periodicity = struct('Bounds', [], 'Tolerance', []);
        end

    end
    methods (Access = private)

        function validatePeriodicity(obj, vertexTables, faceTable, boundary, tolerance)
            assert(isequal(boundary(:), obj.Boundary(:)) && iscell(vertexTables) && ...
                (isempty(vertexTables) || isvector(vertexTables)) && isnumeric(faceTable) && ...
                isreal(faceTable) && isequal(size(faceTable), [obj.NFaces, obj.NFaces]) && ...
                all(isfinite(nonzeros(faceTable))) && all(nonzeros(faceTable) == 1) && ...
                isequal(faceTable, faceTable.') && all(sum(faceTable, 2) <= 1) && ...
                ~any(diag(faceTable)), ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                'Periodic faces must form an irreflexive reversible boundary matching.');
            [left, right] = find(faceTable);
            assert(all(ismember([left; right], obj.Boundary)), ...
                'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                'Only boundary faces may be paired.');
            maps = cell(1, numel(vertexTables));
            for k = 1:numel(vertexTables)
                table = vertexTables{k};
                assert(isnumeric(table) && isreal(table) && ...
                    isequal(size(table), [obj.NVertices, obj.NVertices]) && ...
                    all(isfinite(nonzeros(table))) && all(nonzeros(table) == 1) && ...
                    all(sum(table, 2) <= 1) && all(sum(table, 1) <= 1), ...
                    'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                    'Each vertex translation must be a partial bijection.');
                [source, target] = find(table);
                map = zeros(obj.NVertices, 1);
                map(source) = target;
                maps{k} = map;
                if ~isempty(source)
                    shifts = obj.Vertices(target, :) - obj.Vertices(source, :);
                    assert(all(abs(shifts-shifts(1, :)) <= 2*tolerance, 'all'), ...
                        'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                        'Each vertex map must represent one geometric translation.');
                end
            end
            for k = 1:numel(left)
                source = obj.Faces(left(k), :);
                target = sort(obj.Faces(right(k), :));
                matched = false;
                for m = 1:numel(maps)
                    if isequal(sort(maps{m}(source).'), target)
                        matched = true;
                        break;
                    end
                end
                assert(matched, 'mdemat:data:mesh:Triangulation:InvalidPeriodicity', ...
                    'Periodic face pairs must agree with the vertex translations.');
            end
        end

        function checkFace(obj, face)
            assert(isnumeric(face) && isscalar(face) && isfinite(face) && face == fix(face) && face >= 1 && face <= obj.NDims + 1, ...
                   'mdemat:data:mesh:Triangulation:InvalidFace', 'Invalid local simplex face.');
        end

    end
end

