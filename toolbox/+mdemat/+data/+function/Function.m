classdef (Abstract) Function < handle
    %FUNCTION Mapping with explicit component and sampling axes.
    %   For f:R^d->C^m, X is d-by-sampling-shape and eval(X) is
    %   m-by-sampling-shape. diff(X,alpha) uses a nonnegative integer
    %   multi-index; alpha=0 returns eval(X). Structural dimensions are
    %   fixed by the concrete constructor. Empty batches are valid.

    properties (SetAccess = protected)
        NDims % Input dimension d
        NCodims % Output dimension m (not mathematical codimension)
    end

    methods
        function obj = Function(options)
            arguments
                options.nDims (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
                options.nCodims (1, 1) double {mustBeFinite, mustBeInteger, mustBeNonnegative}
            end
            assert(options.nDims <= flintmax && options.nCodims <= flintmax, ...
                'mdemat:data:function:Function:InvalidInput', ...
                'Dimensions must be exactly representable integers.');
            obj.NDims = options.nDims;
            obj.NCodims = options.nCodims;
        end

        function values = eval(obj, points)
            %EVAL Evaluate while preserving every sampling axis.
            arguments
                obj mdemat.data.function.Function
                points {mustBeNumeric}
            end
            obj.checkInput(points);
            shape = size(points);
            batch = reshape(points, obj.NDims, []);
            if isempty(batch) || obj.NCodims == 0
                values = zeros(obj.NCodims, size(batch, 2), 'like', points);
            else
                values = obj.evalImpl(batch);
            end
            obj.checkOutput(values, size(batch, 2));
            values = reshape(values, [obj.NCodims, shape(2:end)]);
        end

        function values = diff(obj, points, order)
            %DIFF Evaluate a partial derivative; zero order is evaluation.
            arguments
                obj mdemat.data.function.Function
                points {mustBeNumeric}
                order {mustBeNumeric}
            end
            obj.checkInput(points);
            valid = isreal(order) && isvector(order) && numel(order) == obj.NDims && ...
                all(isfinite(order(:)) & order(:) >= 0 & order(:) == fix(order(:))) && ...
                all(order(:) <= flintmax);
            assert(valid, 'mdemat:data:function:Function:InvalidInput', ...
                'Derivative order must contain one finite nonnegative integer per input axis.');
            order = double(order(:).');
            if all(order == 0)
                values = obj.eval(points);
                return;
            end
            shape = size(points);
            batch = reshape(points, obj.NDims, []);
            if isempty(batch) || obj.NCodims == 0
                values = zeros(obj.NCodims, size(batch, 2), 'like', points);
            else
                values = obj.diffImpl(batch, order);
            end
            obj.checkOutput(values, size(batch, 2));
            values = reshape(values, [obj.NCodims, shape(2:end)]);
        end

        function jacobian = jacobian(obj, points)
            %JACOBIAN Return m-by-d-by-sampling-shape, J_ij=partial_j f_i.
            arguments
                obj mdemat.data.function.Function
                points {mustBeNumeric}
            end
            obj.checkInput(points);
            shape = size(points);
            batch = reshape(points, obj.NDims, []);
            jacobian = zeros(obj.NCodims, obj.NDims, size(batch, 2), class(points));
            for axis = 1:obj.NDims
                order = zeros(1, obj.NDims);
                order(axis) = 1;
                derivative = obj.diff(batch, order);
                jacobian(:, axis, :) = reshape(derivative, obj.NCodims, 1, size(batch, 2));
            end
            jacobian = reshape(jacobian, [obj.NCodims, obj.NDims, shape(2:end)]);
        end

        function gradient = gradient(obj, points)
            %GRADIENT Return d-by-sampling-shape for a scalar function.
            arguments
                obj mdemat.data.function.Function
                points {mustBeNumeric}
            end
            assert(obj.NCodims == 1, ...
                'mdemat:data:function:Function:NotScalarValued', ...
                'Gradient is only defined for scalar-valued functions.');
            shape = size(points);
            gradient = reshape(obj.jacobian(points), [obj.NDims, shape(2:end)]);
        end
    end

    methods (Access = protected)
        function checkInput(obj, points)
            assert(isfloat(points) && size(points, 1) == obj.NDims, ...
                'mdemat:data:function:Function:InvalidInput', ...
                'Points must be a single/double array with NDims rows.');
        end

        function checkOutput(obj, values, count)
            assert(isnumeric(values) && ismatrix(values) && ...
                size(values, 1) == obj.NCodims && size(values, 2) == count, ...
                'mdemat:data:function:Function:InvalidOutput', ...
                'Implementation must return NCodims rows and one column per point.');
        end

        function values = diffImpl(obj, ~, ~)
            error('mdemat:data:function:Function:NotImplemented', ...
                'Derivatives are not implemented by %s.', class(obj));
            values = []; %#ok<UNRCH>
        end
    end

    methods (Abstract, Access = protected)
        values = evalImpl(obj, points)
    end
end
