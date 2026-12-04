classdef Sphere < mdemat.data.geometry.Geometry
    % SPHERE Euclidean surface |x-center|=radius in NDims dimensions.
    %   isOnBoundary means membership of this surface, not its topological
    %   boundary. isInside is false. S^0 has counting measure two for every
    %   positive radius, and a radius-zero singleton has H^0 measure one.
    properties (SetAccess = private)
        Center
        Radius
    end
    properties (Dependent)
        BBox
        NSphDims
    end
    methods

        function obj = Sphere(center, radius)
            assert(isfloat(center) && isreal(center) && isvector(center) && ...
                   ~isempty(center) && all(isfinite(center)) && isfloat(radius) && ...
                   isreal(radius) && isscalar(radius) && isfinite(radius) && radius >= 0, ...
                   'mdemat:data:geometry:Sphere:InvalidInput', 'Center/radius require finite real single/double values; radius is nonnegative.');
            obj@mdemat.data.geometry.Geometry(numel(center));
            obj.Center = double(center(:).');
            obj.Radius = double(radius);
        end

        function box = get.BBox(obj)
            box = reshape([obj.Center - obj.Radius; obj.Center + obj.Radius], [], 1);
        end

        function n = get.NSphDims(obj)
            n = obj.NDims - 1;
        end

        function m = magnitude(obj)
            if obj.NDims == 1
                m = 1 + (obj.Radius > 0);
                return
            end
            if obj.Radius == 0
                m = 0;
                return
            end
            m = exp(log(2) + obj.NDims / 2 * log(pi) - gammaln(obj.NDims / 2) + (obj.NDims - 1) * log(obj.Radius));
        end

        function tf = isInside(obj, x)
            [~, shape] = obj.pointBatch(x);
            tf = false([1, shape(2:end)]);
        end

        function tf = isOnBoundary(obj, x)
            [x, shape] = obj.pointBatch(x);
            delta = x - obj.Center(:);
            r = zeros(1, size(x, 2));
            for k = 1:obj.NDims
                r = hypot(r, delta(k, :));
            end
            scale = max(max(abs(x), [], 1), max(abs(obj.Center)));
            scale = max(scale, obj.Radius);
            tf = reshape(abs(r - obj.Radius) <= 16 * eps(scale), [1, shape(2:end)]);
        end

        function s = cartesianToSpherical(obj, x)
            [x, shape] = obj.pointBatch(x);
            assert(all(obj.isOnBoundary(x), 'all'), ...
                   'mdemat:data:geometry:Sphere:InvalidInput', 'Points must belong to the surface.');
            if obj.NDims == 1
                s = reshape(x, shape);
                return
            end
            assert(obj.Radius > 0, 'mdemat:data:geometry:Sphere:InvalidInput', ...
                   'A collapsed sphere has no angular chart.');
            ball = mdemat.data.geometry.Ball(obj.Center, obj.Radius);
            full = ball.cartesianToSpherical(x);
            s = full(2:end, :);
            s = reshape(s, [obj.NDims - 1, shape(2:end)]);
        end

        function x = sphericalToCartesian(obj, s)
            if obj.NDims == 1
                [s, shape] = obj.pointBatch(s);
                assert(all(obj.isOnBoundary(s), 'all'), ...
                       'mdemat:data:geometry:Sphere:InvalidInput', 'Cartesian points must belong to S^0.');
                x = reshape(s, shape);
                return
            end
            [s, shape] = obj.pointBatch(s, obj.NDims - 1);
            assert(obj.Radius > 0, 'mdemat:data:geometry:Sphere:InvalidInput', ...
                   'A collapsed sphere has no angular chart.');
            assert(all(s(1:end - 1, :) >= 0 & s(1:end - 1, :) <= pi, 'all') && ...
                   all(s(end, :) >= 0 & s(end, :) <= 2 * pi), ...
                   'mdemat:data:geometry:Sphere:InvalidInput', 'Invalid spherical angles.');
            ball = mdemat.data.geometry.Ball(obj.Center, obj.Radius);
            x = ball.sphericalToCartesian([repmat(obj.Radius, 1, size(s, 2)); s]);
            x = reshape(x, [obj.NDims, shape(2:end)]);
        end

    end
    methods (Static)

        function obj = unit(nDims)
            arguments
                nDims (1, 1) double {mustBePositive, mustBeInteger}
            end
            obj = mdemat.data.geometry.Sphere(zeros(1, nDims), 1);
        end

    end
end
