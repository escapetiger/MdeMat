classdef Orthotope < mdemat.data.geometry.Geometry
    % ORTHOTOPE Product of closed intervals, including unbounded intervals.
    %   Only bounds are stored. Vertices/Faces are explicit, budgeted views
    %   for finite domains. BBox is [a1;b1;a2;b2;...].
    properties (SetAccess = private)
        Lower
        Upper
    end
    properties (Dependent)
        NFaces
        OutwardNormals
        BBox
        Vertices
        Faces
    end
    methods

        function obj = Orthotope(bbox)
            assert(isfloat(bbox) && isreal(bbox) && isvector(bbox) && ...
                   ~isempty(bbox) && mod(numel(bbox), 2) == 0 && ~any(isnan(bbox)), ...
                   'mdemat:data:geometry:Orthotope:InvalidInput', ...
                   'Bounds must be a real single/double vector of even positive length.');
            bbox = double(bbox(:));
            lower = bbox(1:2:end).';
            upper = bbox(2:2:end).';
            assert(all(lower <= upper) && all(lower < Inf) && all(upper > -Inf), ...
                   'mdemat:data:geometry:Orthotope:InvalidInput', ...
                   'Require ordered bounds, finite or -Inf below and finite or +Inf above.');
            obj@mdemat.data.geometry.Geometry(numel(lower));
            obj.Lower = lower;
            obj.Upper = upper;
        end

        function n = get.NFaces(obj)
            n = 2 * obj.NDims;
        end

        function n = get.OutwardNormals(obj)
            n = kron(eye(obj.NDims), [-1, 1]);
        end

        function box = get.BBox(obj)
            box = reshape([obj.Lower; obj.Upper], [], 1);
        end

        function v = get.Vertices(obj)
            obj.checkExpansion();
            % Endpoints can be finite when upper-lower overflows. Selecting
            % them directly also avoids the undefined product Inf*0.
            count = 2^obj.NDims;
            v = repmat(obj.Lower(:), 1, count);
            for k = 1:obj.NDims
                upper = logical(bitget(0:count - 1, obj.NDims - k + 1));
                v(k, upper) = obj.Upper(k);
            end
        end

        function f = get.Faces(obj)
            obj.checkExpansion();
            bits = false(2^obj.NDims, obj.NDims);
            for k = 1:obj.NDims
                bits(:, k) = bitget((0:2^obj.NDims - 1).', obj.NDims - k + 1);
            end
            f = cell(1, 2 * obj.NDims);
            for k = 1:obj.NDims
                f{2 * k - 1} = find(~bits(:, k)).';
                f{2 * k} = find(bits(:, k)).';
            end
        end

        function m = magnitude(obj)
            h = obj.Upper - obj.Lower;
            if any(h == 0)
                m = 0;
            else
                m = prod(h);
            end
        end

        function tf = isInside(obj, x)
            [x, shape] = obj.pointBatch(x);
            tf = all(x > obj.Lower(:) & x < obj.Upper(:), 1);
            tf = reshape(tf, [1, shape(2:end)]);
        end

        function tf = isOnBoundary(obj, x)
            [x, shape] = obj.pointBatch(x);
            closed = all(x >= obj.Lower(:) & x <= obj.Upper(:), 1);
            interior = all(x > obj.Lower(:) & x < obj.Upper(:), 1);
            tf = reshape(closed & ~interior, [1, shape(2:end)]);
        end

    end
    methods (Static)

        function obj = unit(nDims)
            arguments
                nDims (1, 1) double {mustBePositive, mustBeInteger}
            end
            obj = mdemat.data.geometry.Orthotope(repmat([-0.5, 0.5], 1, nDims));
        end

    end
    methods (Access = private)

        function checkExpansion(obj)
            assert(all(isfinite(obj.BBox)), ...
                   'mdemat:data:geometry:Orthotope:UnboundedVertices', ...
                   'Unbounded intervals have no finite vertex expansion.');
            assert(obj.NDims <= 20 && obj.NDims * 2^obj.NDims <= 2^24, ...
                   'mdemat:data:geometry:Orthotope:ExpansionBudget', ...
                   'Explicit vertices/faces exceed the expansion budget.');
        end

    end
end
