classdef Grid < mdemat.data.mesh.Mesh
    % GRID Tensor-product mesh with explicit axes or a proven affine map.
    %   Grid(axes) retains finite strictly increasing coordinate vectors.
    %   Grid.uniform(bounds,resolution) records the affine axes explicitly;
    %   rounded vertex differences never determine its mapping scale.
    properties (SetAccess = private)
        AffineAxes = struct([])
        Indexer
    end
    properties (Access = private)
        ExplicitAxes = {}
    end
    properties (Dependent)
        Vertices
        Elements
        Resolution
        Centroids
        Spacings
        Boundary
        BBox
        NDims
        NVertices
        NElements
        NVerticesPerElement
        AllElementMultiIndices
        IsUniform
    end
    methods

        function obj = Grid(vertices)
            valid = iscell(vertices) && isvector(vertices) && ~isempty(vertices) && ...
                all(cellfun(@(x) isfloat(x) && isreal(x) && isvector(x) && ...
                            numel(x) >= 2 && all(isfinite(x)), vertices));
            assert(valid, 'MdeMat:Grid:InvalidVertices', ...
                   'Each grid axis requires finite strictly increasing vertices.');
            axes = cellfun(@(x) double(x(:).'), vertices(:).', 'UniformOutput', false);
            assert(all(cellfun(@(x) all(isfinite(diff(x))) && all(diff(x) > 0), axes)), ...
                'MdeMat:Grid:InvalidVertices', 'Each grid axis requires finite positive double spacings.');
            obj.ExplicitAxes = axes;
            resolution = cellfun(@(x) numel(x) - 1, obj.ExplicitAxes);
            assert(prod(resolution) <= flintmax, 'mdemat:data:mesh:Grid:Capacity', 'Grid indices exceed exact integer range.');
            obj.Indexer = mdemat.data.index.MultiIndexer(shape = resolution);
        end

        function v = get.Vertices(obj)
            if isempty(obj.AffineAxes)
                v = obj.ExplicitAxes;
                return
            end
            v = cell(1, numel(obj.AffineAxes));
            for k = 1:numel(v)
                a = obj.AffineAxes(k);
                v{k} = a.Lower + (0:a.Count) * a.Spacing;
                v{k}([1, end]) = [a.Lower, a.Upper];
            end
        end

        function e = get.Elements(obj)
            e = arrayfun(@(n) 1:n, obj.Resolution, 'UniformOutput', false);
        end

        function r = get.Resolution(obj)
            r = obj.Indexer.Shape;
        end

        function c = get.Centroids(obj)
            if ~isempty(obj.AffineAxes)
                c = arrayfun(@(a) a.Lower + ((0:a.Count - 1) + 0.5) * a.Spacing, obj.AffineAxes, 'UniformOutput', false);
            else
                c = cellfun(@(x) x(1:end - 1) / 2 + x(2:end) / 2, obj.ExplicitAxes, 'UniformOutput', false);
            end
        end

        function h = get.Spacings(obj)
            if ~isempty(obj.AffineAxes)
                h = arrayfun(@(a) repmat(a.Spacing, 1, a.Count), obj.AffineAxes, 'UniformOutput', false);
            else
                h = cellfun(@diff, obj.ExplicitAxes, 'UniformOutput', false);
            end
        end

        function b = get.Boundary(obj)
            r = obj.Resolution;
            b = cell(1, 2 * obj.NDims);
            for k = 1:obj.NDims
                factors = arrayfun(@(n) 1:n, r, 'UniformOutput', false);
                factors{k} = 1;
                b{2 * k - 1} = factors;
                factors{k} = r(k);
                b{2 * k} = factors;
            end
        end

        function box = get.BBox(obj)
            if obj.IsUniform
                box = reshape([[obj.AffineAxes.Lower]; [obj.AffineAxes.Upper]], [], 1);
            else
                v = obj.Vertices;
                box = reshape([cellfun(@(x) x(1), v); cellfun(@(x) x(end), v)], [], 1);
            end
        end

        function d = get.NDims(obj)
            d = numel(obj.Resolution);
        end

        function n = get.NVertices(obj)
            n = prod(obj.Resolution + 1);
        end

        function n = get.NElements(obj)
            n = prod(obj.Resolution);
        end

        function n = get.NVerticesPerElement(obj)
            n = 2^obj.NDims;
        end

        function m = get.AllElementMultiIndices(obj)
            m = obj.Indexer.linearToMulti((1:obj.NElements).');
        end

        function tf = get.IsUniform(obj)
            tf = ~isempty(obj.AffineAxes);
        end

        function ids = getInternalElements(obj)
            m = obj.AllElementMultiIndices;
            ids = find(all(m > 1 & m < obj.Resolution, 2));
        end

        function ids = getBoundaryElements(obj, face)
            if nargin < 2
                m = obj.AllElementMultiIndices;
                ids = find(any(m == 1 | m == obj.Resolution, 2));
            else
                obj.checkFace(face);
                ids = obj.findBoundaryElements((1:obj.NElements).', face);
            end
        end

        function ids = findInternalElements(obj, ids, face)
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            m = obj.Indexer.linearToMulti(ids);
            axis = ceil(face / 2);
            if mod(face, 2)
                keep = m(:, axis) > 1;
            else
                keep = m(:, axis) < obj.Resolution(axis);
            end
            ids = ids(keep);
        end

        function ids = findBoundaryElements(obj, ids, face)
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            m = obj.Indexer.linearToMulti(ids);
            axis = ceil(face / 2);
            if mod(face, 2)
                keep = m(:, axis) == 1;
            else
                keep = m(:, axis) == obj.Resolution(axis);
            end
            ids = ids(keep);
        end

        function [neighbor, otherFace] = findNeighborElements(obj, ids, face, padding)
            if nargin < 4
                padding = 'empty';
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            assert(ismember(string(padding), ["wrap", "empty"]), ...
                   'mdemat:data:mesh:Grid:InvalidBoundary', 'Use topology padding wrap or empty.');
            m = obj.Indexer.linearToMulti(ids);
            axis = ceil(face / 2);
            m(:, axis) = m(:, axis) + 1 - 2 * mod(face, 2);
            neighbor = obj.Indexer.multiToLinear(m, pad = padding);
            otherFace = repmat(2 * axis - 1 + mod(face, 2), numel(ids), 1);
            otherFace(neighbor == 0) = 0;
        end

        function graph = graphify(obj)
            vertices = cellfun(@(x) x(:), obj.Vertices, 'UniformOutput', false);
            edges = arrayfun(@(n) [(1:n).', (2:n + 1).'], obj.Resolution, 'UniformOutput', false);
            graph = mdemat.data.mesh.SeparableGraph(vertices, edges);
        end

        function y = collocate(obj, x, ids)
            if nargin < 3
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            d = obj.NDims;
            if iscell(x)
                assert(isvector(x) && numel(x) == d && ...
                    all(cellfun(@(value) isfloat(value) && isreal(value) && ...
                        (isvector(value) || isempty(value)) && all(isfinite(value), 'all'), x)), ...
                    'mdemat:data:mesh:Grid:InvalidPoints', ...
                    'Each axis requires a finite real single/double point vector.');
                y = cell(d, 1);
                if nargin < 3
                    c = obj.Centroids;
                    h = obj.Spacings;
                    for k = 1:d
                        y{k} = reshape(c{k} + h{k} .* double(x{k}(:)), [], 1);
                    end
                else
                    [c, h] = obj.selectedAxisData(ids);
                    for k = 1:d
                        y{k} = reshape(c(k, :) + h(k, :) .* double(x{k}(:)), [], 1);
                    end
                end
                return
            end
            assert(isfloat(x) && isreal(x) && size(x, 1) == d && all(isfinite(x), 'all'), ...
                   'mdemat:data:mesh:Grid:InvalidPoints', 'Reference points require finite real d-by-N coordinates.');
            [c, h] = obj.selectedAxisData(ids);
            x = double(reshape(x, d, []));
            y = reshape(reshape(c, d, 1, []) + reshape(h, d, 1, []) .* x, d, []);
        end

        function h = computeMeasure(obj)
            if strcmp(class(obj), 'mdemat.data.mesh.Grid') && ~isempty(obj.AffineAxes)
                % The affine spacings are already certified at construction;
                % do not expand a constant vector for every axis interval.
                spacing = [obj.AffineAxes.Spacing];
                if isa(spacing, 'double') && ~issparse(spacing)
                    h = min(spacing);
                    return
                end
            end
            h = min(cellfun(@min, obj.Spacings));
        end

        function j = computeElementJacobians(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            [~, h] = obj.selectedAxisData(ids);
            j = reshape(h, obj.NDims, 1, []) .* eye(obj.NDims);
        end

        function j = computeElementInverseJacobians(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            [~, h] = obj.selectedAxisData(ids);
            j = reshape(1 ./ h, obj.NDims, 1, []) .* eye(obj.NDims);
        end

        function determinant = computeElementJacobianDeterminants(obj, ids)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            ids = obj.elementSelection(ids);
            [~, h] = obj.selectedAxisData(ids);
            determinant = prod(h, 1).';
        end

        function determinant = computeFaceJacobianDeterminants(obj, ids, face)
            if nargin < 2
                ids = (1:obj.NElements).';
            end
            if nargin < 3
                face = 1;
            end
            ids = obj.elementSelection(ids);
            obj.checkFace(face);
            [~, h] = obj.selectedAxisData(ids);
            h(ceil(face / 2), :) = [];
            determinant = prod(h, 1).';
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
            normal = zeros(obj.NDims, numel(ids));
            normal(ceil(face / 2), :) = 1 - 2 * mod(face, 2);
        end


    end
    methods (Static)

        function obj = uniform(bounds, resolution)
            assert(isfloat(bounds) && isreal(bounds) && isvector(bounds) && ...
                   ~isempty(bounds) && mod(numel(bounds), 2) == 0 && all(isfinite(bounds)), ...
                   'mdemat:data:mesh:Grid:InvalidBounds', 'Bounds require finite alternating endpoint pairs.');
            assert(isnumeric(resolution) && isreal(resolution) && isvector(resolution), ...
                   'mdemat:data:mesh:Grid:InvalidResolution', 'Resolution must be a real numeric vector.');
            bounds = double(bounds(:));
            resolution = double(resolution(:).');
            lower = bounds(1:2:end).';
            upper = bounds(2:2:end).';
            assert(isnumeric(resolution) && isreal(resolution) && numel(resolution) == numel(lower) && ...
                   all(isfinite(resolution)) && all(resolution >= 1 & resolution == fix(resolution)) && ...
                   all(upper > lower) && all(resolution <= 1e7), ...
                   'mdemat:data:mesh:Grid:InvalidResolution', 'Positive counts must match strictly increasing bounds.');
            % Reject an impossible product before constructing any full axis.
            count = 1;
            for axisCount = resolution
                assert(count <= flintmax/axisCount, 'mdemat:data:mesh:Grid:Capacity', ...
                    'Grid indices exceed exact integer range.');
                count = count*axisCount;
            end
            spacing = (upper - lower) ./ resolution;
            assert(all(isfinite(spacing) & spacing > 0), 'mdemat:data:mesh:Grid:InvalidBounds', 'Affine spacing must be positive and finite.');
            % A conservative rounding bound certifies strictly increasing
            % affine vertices without materializing them. Division, index
            % multiplication and coordinate translation each contribute at
            % most a few ulps at this scale. The factor 16 leaves room for
            % both adjacent vertices and the explicitly retained endpoints.
            % Near-ulp/subnormal axes keep the complete original validation.
            resolved = false;
            if isa(lower, 'double') && ~issparse(lower)
                scale = max(abs([lower; upper; upper-lower]), [], 1);
                resolved = all(spacing > 16*eps(scale));
            end
            vertices = cell(1, numel(lower));
            for k = 1:numel(lower)
                if resolved
                    vertices{k} = [lower(k), upper(k)];
                else
                    vertices{k} = lower(k) + (0:resolution(k)) * spacing(k);
                    vertices{k}([1, end]) = [lower(k), upper(k)];
                end
            end
            obj = mdemat.data.mesh.Grid(vertices);
            if resolved
                obj.Indexer = mdemat.data.index.MultiIndexer(shape=resolution);
            end
            obj.AffineAxes = struct('Lower', num2cell(lower), 'Upper', num2cell(upper), ...
                                    'Count', num2cell(resolution), 'Spacing', num2cell(spacing));
            obj.ExplicitAxes = {};
        end

    end
    methods (Access = private)

        function checkFace(obj, face)
            assert(isnumeric(face) && isscalar(face) && isfinite(face) && ...
                   face == fix(face) && face >= 1 && face <= 2 * obj.NDims, ...
                   'mdemat:data:mesh:Grid:InvalidFace', 'Invalid local face.');
        end

        function [c, h] = selectedAxisData(obj, ids)
            m = obj.Indexer.linearToMulti(ids);
            d = obj.NDims;
            c = zeros(d, numel(ids));
            h = c;
            if ~isempty(obj.AffineAxes)
                for k = 1:d
                    a = obj.AffineAxes(k);
                    h(k, :) = a.Spacing;
                    c(k, :) = a.Lower + (m(:, k).' - 0.5) * a.Spacing;
                end
            else
                for k = 1:d
                    a = obj.ExplicitAxes{k};
                    left = a(m(:, k));
                    right = a(m(:, k) + 1);
                    c(k, :) = left / 2 + right / 2;
                    h(k, :) = right - left;
                end
            end
        end

    end
end
