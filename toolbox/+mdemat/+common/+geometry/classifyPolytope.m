function [inside, boundary, outside] = classifyPolytope(polytope, x, options)
    % CLASSIFYPOLYTOPE Classify points in a full-dimensional convex polytope.
    %   [I,B,O] = classifyPolytope(P,X) returns mutually exclusive logical arrays
    %   with a singleton first axis. P contains d-by-nv vertices and a complete
    %   facet cover. Concave/incomplete/degenerate descriptions are rejected;
    %   vertices are never silently replaced by their convex hull.
    arguments
        polytope (1, 1) mdemat.data.geometry.Polytope
        x {mustBeNumeric, mustBeReal, mustBeFinite}
        options.tolerance = []
    end
    v = polytope.Vertices;
    d = polytope.NDims;
    shape = size(x);
    assert(size(x, 1) == d, 'mdemat:common:geometry:classifyPolytope:DimensionMismatch', ...
           'Coordinates require %d rows.', d);
    e = v(:, 2:end) - v(:, 1);
    scale = max(abs(e), [], 'all');
    assert(isfinite(scale) && scale > 0 && rank(e / scale) == d, ...
           'mdemat:common:geometry:classifyPolytope:InvalidPolytope', 'Vertices must span a resolvable full-dimensional domain.');
    if isempty(options.tolerance)
        tolerance = 32 * eps(scale) + 16 * eps(max(abs(v), [], 'all'));
    else
        tolerance = options.tolerance;
        assert(isnumeric(tolerance) && isreal(tolerance) && isscalar(tolerance) && isfinite(tolerance) && tolerance >= 0, ...
               'mdemat:common:geometry:classifyPolytope:InvalidTolerance', 'Tolerance is a finite nonnegative distance.');
    end
    if d == 1
        [~, lo] = min(v);
        [~, hi] = max(v);
        hull = [lo; hi];
    else
        hull = convhulln((v - v(:, 1)).');
    end
    normals = zeros(d, polytope.NFaces);
    origins = zeros(d, polytope.NFaces);
    covered = false(size(hull, 1), 1);
    for k = 1:polytope.NFaces
        indices = polytope.Faces{k};
        u = v(:, indices);
        edges = (u(:, 2:end) - u(:, 1)) / scale;
        n = null(edges.');
        assert(size(n, 2) == 1, 'mdemat:common:geometry:classifyPolytope:InvalidFacet', 'A facet must span a codimension-one plane.');
        distances = n.' * (v - u(:, 1));
        assert(all(abs(distances(indices)) <= tolerance) && ...
               (all(distances <= tolerance) || all(distances >= -tolerance)), ...
               'mdemat:common:geometry:classifyPolytope:Nonconvex', 'Facets must support the entire convex domain.');
        if any(distances > tolerance)
            n = -n;
        end
        normals(:, k) = n;
        origins(:, k) = u(:, 1);
        covered = covered | all(ismember(hull, indices), 2);
    end
    assert(all(covered), 'mdemat:common:geometry:classifyPolytope:IncompleteFaces', ...
           'Facet connectivity must cover every convex-hull facet.');
    x = reshape(x, d, []);
    closed = true(1, size(x, 2));
    inside = closed;
    for k = 1:polytope.NFaces
        distance = normals(:, k).' * (x - origins(:, k));
        closed = closed & distance <= tolerance;
        inside = inside & distance < -tolerance;
    end
    boundary = closed & ~inside;
    outside = ~closed;
    inside = reshape(inside, [1, shape(2:end)]);
    boundary = reshape(boundary, [1, shape(2:end)]);
    outside = reshape(outside, [1, shape(2:end)]);
end
