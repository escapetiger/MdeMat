classdef DerivativeOperator < mdemat.common.fdm.FiniteDifferenceOperator
    %DERIVATIVEOPERATOR One Cartesian mixed derivative D^alpha on a fixed Grid.
    methods
        function obj=DerivativeOperator(grid,orders,options)
            arguments
                grid (1,1) mdemat.data.mesh.Grid
                orders (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
                options.location (1,:) string = "node"
                options.periodic (1,:) logical = false
                options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
                options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.axisClosures (1,:) cell = {}
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj@mdemat.common.fdm.FiniteDifferenceOperator(grid,orders,1,options);
        end
    end
end
