classdef ScaledFiniteDifferencePoissonProbe < mdemat.application.elliptic.FiniteDifferencePoissonSolver
    methods
        function obj=ScaledFiniteDifferencePoissonProbe(grid)
            obj@mdemat.application.elliptic.FiniteDifferencePoissonSolver(grid);
        end
    end
    methods (Access=protected)
        function method=createSpatialOperator(obj,settings)
            args=namedargs2cell(settings);method=ScaledLaplacianProbe(obj.Grid,args{:});
        end
    end
end
