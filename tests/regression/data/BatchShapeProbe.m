classdef BatchShapeProbe < mdemat.data.function.Function
    % Test-only invalid implementation: right component axis, wrong batch axis.
    methods
        function obj = BatchShapeProbe()
            obj@mdemat.data.function.Function(nDims=2, nCodims=3);
        end
    end
    methods (Access = protected)
        function values = evalImpl(~, ~)
            values = ones(3, 1);
        end
        function values = diffImpl(~, ~, ~)
            values = ones(3, 1);
        end
    end
end
