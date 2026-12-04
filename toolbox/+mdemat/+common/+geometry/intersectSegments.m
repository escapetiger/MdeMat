function [X, TF] = intersectSegments(X1, X2, X3, X4, options)
    % INTERSECTSEGMENTS Unique finite segment-segment intersections.
    %
    %   [X, TF] = intersectSegments(X1, X2, X3, X4) computes the
    %   intersection between line segments X1-X2 and X3-X4.
    %
    %   [X, TF] = intersectSegments(X1, X2, X3, X4, tol=tol) uses the
    %   specified numerical @a tol tolerance.

    arguments
        X1 {mustBeNumeric}
        X2 {mustBeNumeric}
        X3 {mustBeNumeric}
        X4 {mustBeNumeric}
        options.tol = []
    end

    assert(isreal(X1) && isreal(X2) && all(isfinite(X1), 'all') && all(isfinite(X2), 'all'), ...
           'mdemat:common:geometry:SegmentBySegmentIntersector:InvalidInput', 'Endpoints must be finite and real.');
    assert(isequal(size(X1), size(X2), size(X3), size(X4)) && ...
           isreal(X3) && isreal(X4) && all(isfinite(X3), 'all') && all(isfinite(X4), 'all'), ...
           'mdemat:common:geometry:SegmentBySegmentIntersector:InvalidInput', 'Endpoint shapes must match and all values be finite and real.');
    assert(isempty(options.tol) || (isnumeric(options.tol) && isreal(options.tol) && ...
           isscalar(options.tol) && isfinite(options.tol) && options.tol > 0), ...
           'mdemat:common:geometry:SegmentBySegmentIntersector:InvalidInput', 'Tolerance must be a positive finite distance.');

    nd = size(X1, 1);
    assert(nd >= 2, 'mdemat:common:geometry:SegmentBySegmentIntersector:DimensionMismatch', ...
           'Segment coordinates require at least two rows.');
    [X, TF] = intersectND(X1, X2, X3, X4, options.tol);
end

function [X, TF] = intersectND(X1, X2, X3, X4, requestedTolerance)
    % INTERSECTND Internal method for n-dimensional intersection
    % computation.

    [d, n] = size(X1);
    X = nan(d, n);
    TF = false(1, n);
    for i = 1:n
        p1 = X1(:, i);
        p2 = X2(:, i);
        p3 = X3(:, i);
        p4 = X4(:, i);
        v1 = p2 - p1;
        v2 = p4 - p3;
        len1 = norm(v1);
        len2 = norm(v2);
        if ~isfinite(len1) || ~isfinite(len2)
            error('mdemat:geometry:UnrepresentableSegments', ...
                'Segment differences and lengths must be representable at this floating scale.');
        end
        if isempty(requestedTolerance)
            % Each pair has its own symmetric distance scale. A remote,
            % large pair must not change the geometry of another column.
            scale = max(abs([p2-p1; p4-p3]));
            coordinates = max(abs([p1; p2; p3; p4]));
            tol = 32 * eps(scale) + 8 * eps(coordinates);
        else
            tol = requestedTolerance;
        end

        % < First, check if line segments coincide exactly (same endpoints)
        if (norm(p1 - p3) < tol && norm(p2 - p4) < tol) || (norm(p1 - p4) < tol && norm(p2 - p3) < tol)
            % < Line segments have the same endpoints (in same or reversed order)
            if len1 < tol && len2 < tol
                % < Both are points - valid single intersection
                TF(i) = true;
                X(:, i) = p1;
            else
                % < At least one is not a point - infinite intersections
                assert(all(0, 'all'), 'mdemat:common:geometry:SegmentBySegmentIntersector:CoincidentSegments', ...
                       '%s', ['Line segments coincide exactly, ' ...
                              'resulting in more than one intersection point.']);
            end
            continue
        end

        % < Handle zero-length segments (points)
        if len1 < tol && len2 < tol
            % < Both segments are points - check if they're the same point
            if norm(p1 - p3) < tol
                TF(i) = true;
                X(:, i) = p1;
            end
            continue
        elseif len1 < tol
            % < First segment is a point - check if it lies on second segment
            onLine = pointOnLineSegment(p1, p3, p4, tol);
            if onLine
                TF(i) = true;
                X(:, i) = p1;
            end
            continue
        elseif len2 < tol
            % < Second segment is a point - check if it lies on first segment
            onLine = pointOnLineSegment(p3, p1, p2, tol);
            if onLine
                TF(i) = true;
                X(:, i) = p3;
            end
            continue
        end

        % < Handle regular line segments
        % < Check if lines are parallel or collinear

        % < Normalize direction vectors
        u1 = v1 / len1;
        u2 = v2 / len2;

        % The perpendicular endpoint displacement determines whether
        % the directions are indistinguishable at the distance tol.
        alignment = dot(u1, u2);
        parallelError = norm(u1 - alignment * u2);
        if parallelError <= tol / max(len1, len2)
            separation = p3 - p1;
            separation = separation - dot(separation, u1) * u1;
            if norm(separation) > tol
                continue
            end

            % Intersect the projected closed intervals before testing
            % endpoints: a shared endpoint can also bound an overlap.
            t3 = dot(p3 - p1, u1) / len1;
            t4 = dot(p4 - p1, u1) / len1;
            lower = max(0, min(t3, t4));
            upper = min(1, max(t3, t4));
            parameterTolerance = tol / len1;
            if upper < lower - parameterTolerance
                continue
            end
            assert(all(upper - lower <= parameterTolerance, 'all'), ...
                   'mdemat:common:geometry:SegmentBySegmentIntersector:CollinearOverlap', ...
                   '%s', 'Collinear segments overlap in more than one point.');
            parameter = min(1, max(0, (lower + upper) / 2));
            TF(i) = true;
            X(:, i) = p1 + parameter * v1;
            continue
        end

        % < Non-parallel lines - find closest points
        % < Set up the coefficient matrix for the least squares problem
        A = [u1, -u2];
        b = p3 - p1;

        % < Solve for parameters [s; t]
        % Full-column-rank least squares for nonparallel directions.
        theta = A \ b;
        s = theta(1) / len1;
        t = theta(2) / len2;

        % < Store parameters

        % < Compute residual (distance between closest points)
        Y1 = p1 + s * v1;
        Y2 = p3 + t * v2;

        % < Check if closest points are within tolerance and on segments
        if norm(Y1 - Y2) <= tol && s >= 0 && s <= 1 && t >= 0 && t <= 1
            TF(i) = true;

            % < Use midpoint between closest points as intersection
            X(:, i) = Y1 / 2 + Y2 / 2;
        end
    end
    X = X(:, TF);
end

function onLine = pointOnLineSegment(point, lineStart, lineEnd, tol)
    % POINTONLINESEGMENT Determines if a point lies on a line
    % segment.

    % < Get line direction
    lineDir = lineEnd - lineStart;
    lineLength = norm(lineDir);

    % < If line has zero length, check if point is at start
    if lineLength < tol
        onLine = norm(point - lineStart) < tol;
        return
    end

    % < Compute projection parameter
    t = dot(point - lineStart, lineDir / lineLength) / lineLength;

    % < Check if parameter is in [0,1]
    if t < 0 || t > 1
        onLine = false;
        return
    end

    % < Compute closest point on line
    closestPoint = lineStart + t * lineDir;

    % < Check if point is close enough to line
    onLine = norm(point - closestPoint) < tol;
end
