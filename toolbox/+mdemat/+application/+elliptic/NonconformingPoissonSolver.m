classdef NonconformingPoissonSolver < mdemat.application.elliptic.PrimalPoissonSolver
    %NONCONFORMINGPOISSONSOLVER Broken-gradient nonconforming H1 method.
    methods
        function obj=NonconformingPoissonSolver(space,varargin)
            obj@mdemat.application.elliptic.PrimalPoissonSolver(space,"nonconformingH1",varargin{:});
        end
    end
end
