classdef ConformingPoissonSolver < mdemat.application.elliptic.PrimalPoissonSolver
    %CONFORMINGPOISSONSOLVER H1-conforming primal scalar elliptic method.
    methods
        function obj=ConformingPoissonSolver(space,varargin)
            obj@mdemat.application.elliptic.PrimalPoissonSolver(space,"H1",varargin{:});
        end
    end
end
