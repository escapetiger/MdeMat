classdef Ball < mdemat.data.geometry.Geometry
    % BALL Closed Euclidean ball with finite real center and radius.
    %   isInside excludes a scale-aware boundary band. In one dimension
    %   spherical conversion retains the explicit Cartesian convention.
    properties (SetAccess = private)
        Center
        Radius
    end
    properties (Dependent)
        BBox
        Boundary
    end
    methods

        function obj = Ball(center, radius)
            assert(isfloat(center) && isreal(center) && isvector(center) && ...
                   ~isempty(center) && all(isfinite(center)) && isfloat(radius) && ...
                   isreal(radius) && isscalar(radius) && isfinite(radius) && radius >= 0, ...
                   'mdemat:data:geometry:Ball:InvalidInput', 'Center/radius require finite real single/double values; radius is nonnegative.');
            obj@mdemat.data.geometry.Geometry(numel(center));
            obj.Center = double(center(:).');
            obj.Radius = double(radius);
        end

        function box = get.BBox(obj)
            box = reshape([obj.Center - obj.Radius; obj.Center + obj.Radius], [], 1);
        end

        function sphere = get.Boundary(obj)
            sphere = mdemat.data.geometry.Sphere(obj.Center, obj.Radius);
        end

        function m = magnitude(obj)
            if obj.NDims == 1
                m = 2 * obj.Radius;
                return
            end
            if obj.Radius == 0
                m = 0;
                return
            end
            m = exp(obj.NDims / 2 * log(pi) - gammaln(obj.NDims / 2 + 1) + obj.NDims * log(obj.Radius));
        end

        function tf = isInside(obj, x)
            [x, shape] = obj.pointBatch(x);
            [r, tol] = obj.radialDistance(x);
            tf = reshape(r < obj.Radius - tol, [1, shape(2:end)]);
        end

        function tf = isOnBoundary(obj, x)
            [x, shape] = obj.pointBatch(x);
            [r, tol] = obj.radialDistance(x);
            tf = reshape(abs(r - obj.Radius) <= tol, [1, shape(2:end)]);
        end

        function s = cartesianToSpherical(obj, x)
            [x, shape] = obj.pointBatch(x);
            [r, tol] = obj.radialDistance(x);
            assert(all(r <= obj.Radius + tol), ...
                   'mdemat:data:geometry:Ball:InvalidInput', 'Points must belong to the ball.');
            if obj.NDims == 1
                s = reshape(x, shape);
                return
            end
            x = x - obj.Center(:);
            s = zeros(size(x));
            s(1, :) = r;
            for k = 1:obj.NDims - 2
                tail = zeros(1, size(x, 2));
                for j = k:obj.NDims
                    tail = hypot(tail, x(j, :));
                end
                good = tail > 0;
                ratio = max(-1, min(1, x(k, good) ./ tail(good)));
                s(k + 1, good) = acos(ratio);
            end
            s(end, :) = mod(atan2(x(end, :), x(end - 1, :)), 2 * pi);
            s = reshape(s, shape);
        end

        function x = sphericalToCartesian(obj, s)
            [s, shape] = obj.pointBatch(s);
            if obj.NDims == 1
                assert(all(obj.isInside(s) | obj.isOnBoundary(s), 'all'), ...
                       'mdemat:data:geometry:Ball:InvalidInput', 'Cartesian points must belong to the interval.');
                x = reshape(s, shape);
                return
            end
            assert(all(s(1, :) >= 0 & s(1, :) <= obj.Radius + 32 * eps(obj.Radius)) && ...
                   all(s(2:end - 1, :) >= 0 & s(2:end - 1, :) <= pi, 'all') && ...
                   all(s(end, :) >= 0 & s(end, :) <= 2 * pi), ...
                   'mdemat:data:geometry:Ball:InvalidInput', 'Invalid radius or spherical angles.');
            x = zeros(size(s));
            product = s(1, :);
            for k = 1:obj.NDims - 1
                x(k, :) = product .* cos(s(k + 1, :));
                product = product .* sin(s(k + 1, :));
            end
            x(end, :) = product;
            x = x + obj.Center(:);
            x = reshape(x, shape);
        end

    end
    methods (Static)

        function obj = unit(nDims)
            arguments
                nDims (1, 1) double {mustBePositive, mustBeInteger}
            end
            obj = mdemat.data.geometry.Ball(zeros(1, nDims), 1);
        end

    end
    methods (Access = private)

        function [r, tol] = radialDistance(obj, x)
            delta = x - obj.Center(:);
            r = zeros(1, size(x, 2));
            for k = 1:obj.NDims
                r = hypot(r, delta(k, :));
            end
            scale = max(max(abs(x), [], 1), max(abs(obj.Center)));
            scale = max(scale, obj.Radius);
            tol = 16 * eps(scale);
        end

    end
end
