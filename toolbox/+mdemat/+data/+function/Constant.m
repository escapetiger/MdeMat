classdef Constant < mdemat.data.function.Function
    %CONSTANT Constant mapping f(x)=Value, with a finite single/double vector.
    properties (SetAccess = private)
        Value
    end
    methods
        function obj = Constant(nDims, value)
            arguments
                nDims (1, 1) double {mustBeFinite, mustBePositive, mustBeInteger}
                value {mustBeNumeric, mustBeFloat, mustBeFinite, mustBeVector, mustBeNonempty}
            end
            obj@mdemat.data.function.Function(nDims=nDims, nCodims=numel(value));
            obj.Value = value(:);
        end
    end
    methods (Access = protected)
        function values = evalImpl(obj, points)
            values = repmat(obj.Value, 1, size(points, 2));
        end
        function values = diffImpl(obj, points, ~)
            values = zeros(obj.NCodims, size(points, 2), 'like', obj.Value);
        end
    end
end
