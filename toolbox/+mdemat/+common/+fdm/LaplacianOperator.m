classdef LaplacianOperator < mdemat.common.fdm.FiniteDifferenceOperator
    %LAPLACIANOPERATOR Sum direct second derivatives, sum_j D_j^(2).
    % It does not square first-derivative boundary closures.
    methods
        function obj=LaplacianOperator(grid,options)
            arguments
                grid (1,1) mdemat.data.mesh.Grid
                options.location (1,:) string = "node"
                options.periodic (1,:) logical = false
                options.widths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
                options.boundaryWidths (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.axisClosures (1,:) cell = {}
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            obj@mdemat.common.fdm.FiniteDifferenceOperator(grid,2*eye(grid.NDims),ones(grid.NDims,1),options);
        end
    end
end
