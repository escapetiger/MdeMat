classdef PoissonFactoryProbe < mdemat.application.elliptic.LdgPoissonSolver
    properties (SetAccess=private)
        FactoryCalls = 0
        LinearProbe
    end
    methods
        function obj=PoissonFactoryProbe(space)
            obj@mdemat.application.elliptic.LdgPoissonSolver(space);
            obj.LinearProbe=AlgebraDirectProbe(tol=1e-12);
        end
    end
    methods (Access=protected)
        function linear=createLinearSolver(obj,~)
            obj.FactoryCalls=obj.FactoryCalls+1;linear=obj.LinearProbe;
        end
    end
end
