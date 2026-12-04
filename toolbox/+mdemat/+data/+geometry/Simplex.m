classdef Simplex < mdemat.data.geometry.Geometry
    % SIMPLEX Full-dimensional simplex with vertices in columns.
    %   Local face i omits vertex i. Barycentric coordinate i vanishes
    %   precisely on that face inside the closed simplex.
    properties (SetAccess = private)
        Vertices
    end
    properties (Dependent)
        NFaces
        Faces
        OutwardNormals
        BBox
    end
    methods

        function obj = Simplex(v)
            assert(isfloat(v) && isreal(v) && ismatrix(v) && ...
                   all(isfinite(v), 'all') && size(v, 1) >= 1 && size(v, 2) == size(v, 1) + 1, ...
                   'mdemat:data:geometry:Simplex:InvalidInput', ...
                   'Finite real vertices require d-by-(d+1) shape.');
            v = double(v);
            e = v(:, 2:end) - v(:, 1);
            assert(all(isfinite(e), 'all') && rcond(e) > 64 * eps, ...
                   'mdemat:data:geometry:Simplex:InvalidInput', ...
                   'Vertices must be affinely independent and numerically resolvable.');
            obj@mdemat.data.geometry.Geometry(size(v, 1));
            obj.Vertices = v;
        end

        function n = get.NFaces(obj)
            n = obj.NDims + 1;
        end

        function f = get.Faces(obj)
            f = arrayfun(@(i) [1:i - 1, i + 1:obj.NFaces], 1:obj.NFaces, 'UniformOutput', false);
        end

        function box = get.BBox(obj)
            box = reshape([min(obj.Vertices, [], 2), max(obj.Vertices, [], 2)].', [], 1);
        end

        function n = get.OutwardNormals(obj)
            e = obj.Vertices(:, 2:end) - obj.Vertices(:, 1);
            n = e.' \ [ones(obj.NDims, 1), -eye(obj.NDims)];
            n = n ./ vecnorm(n, 2, 1);
        end

        function m = magnitude(obj)
            m = abs(det(obj.Vertices(:, 2:end) - obj.Vertices(:, 1))) / factorial(obj.NDims);
        end

        function tf = isInside(obj, x)
            [x, shape] = obj.pointBatch(x);
            b = obj.cartesianToBarycentric(x);
            tol = obj.barycentricTolerance(x);
            tf = reshape(all(b > tol, 1), [1, shape(2:end)]);
        end

        function tf = isOnBoundary(obj, x)
            [x, shape] = obj.pointBatch(x);
            b = obj.cartesianToBarycentric(x);
            tol = obj.barycentricTolerance(x);
            tf = all(b >= -tol, 1) & any(abs(b) <= tol, 1);
            tf = reshape(tf, [1, shape(2:end)]);
        end

        function b = cartesianToBarycentric(obj, x)
            [x, shape] = obj.pointBatch(x);
            e = obj.Vertices(:, 2:end) - obj.Vertices(:, 1);
            z = e \ (x - obj.Vertices(:, 1));
            b = reshape([1 - sum(z, 1); z], [obj.NDims + 1, shape(2:end)]);
        end

        function x = barycentricToCartesian(obj, b)
            [b, shape] = obj.pointBatch(b, obj.NDims + 1);
            tol = 64 * eps;
            assert(all(abs(sum(b, 1) - 1) <= tol) && all(b >= -tol, 'all'), ...
                   'mdemat:data:geometry:Simplex:InvalidInput', ...
                   'Barycentric coordinates must be nonnegative and sum to one.');
            x = reshape(obj.Vertices * b, [obj.NDims, shape(2:end)]);
        end

        function y = transform(obj, x, v)
            % TRANSFORM Map samples to target simplex columns, point first.
            [x, ~] = obj.pointBatch(x);
            assert(isfloat(v) && isreal(v) && all(isfinite(v), 'all') && ...
                   size(v, 1) == obj.NDims && size(v, 2) == obj.NDims + 1, ...
                   'mdemat:data:geometry:Simplex:InvalidInput', 'Invalid target vertices.');
            v = double(v);
            e = obj.Vertices(:, 2:end) - obj.Vertices(:, 1);
            z = e \ (x - obj.Vertices(:, 1));
            v = reshape(v, obj.NDims, obj.NDims + 1, []);
            a = v(:, 2:end, :) - v(:, 1, :);
            y = pagemtimes(a, z) + v(:, 1, :);
            y = reshape(y, obj.NDims, []);
        end

    end
    methods (Access = private)

        function tol = barycentricTolerance(obj, x)
            e = obj.Vertices(:, 2:end) - obj.Vertices(:, 1);
            scale = max(abs(e), [], 'all');
            coord = max([abs(x(:)); abs(obj.Vertices(:))]);
            tol = 32 * eps / rcond(e) + 8 * eps(coord) / scale / rcond(e);
        end

    end
end
