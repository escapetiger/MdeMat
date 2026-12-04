classdef Linear < mdemat.data.function.Function
    %LINEAR Affine mapping f(x)=A*x+Offset, with finite single/double parameters.
    %   Linear(A,offset=b) accepts a vector of size(A,1) entries. An empty
    %   offset denotes zero. The serialized shift field stores this offset.
    properties (SetAccess = private)
        A
        Offset
    end
    methods
        function obj = Linear(matrix, options)
            arguments
                matrix {mustBeNumeric, mustBeFloat, mustBeFinite, mustBeNonempty}
                options.offset {mustBeNumeric, mustBeFloat, mustBeFinite} = []
            end
            valid = ismatrix(matrix) && (isempty(options.offset) || ...
                (isvector(options.offset) && numel(options.offset) == size(matrix, 1)));
            assert(valid, 'mdemat:data:function:Linear:InvalidInput', ...
                'A must be a matrix and offset must be a vector with size(A,1) entries.');
            obj@mdemat.data.function.Function(nDims=size(matrix, 2), nCodims=size(matrix, 1));
            obj.A = matrix;
            obj.Offset = options.offset(:);
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            values = obj.A * points;
            if ~isempty(obj.Offset)
                values = values + obj.Offset;
            end
        end
        function values = diffImpl(obj, points, order)
            if sum(order) == 1
                values = repmat(obj.A(:, find(order, 1)), 1, size(points, 2));
            else
                values = zeros(obj.NCodims, size(points, 2), 'like', obj.A);
            end
        end
    end
end
