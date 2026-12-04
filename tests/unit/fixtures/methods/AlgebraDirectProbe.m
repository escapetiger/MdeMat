classdef AlgebraDirectProbe < mdemat.common.linalg.DirectSolver
    properties
        FailFactor=false
    end
    properties (SetAccess=private)
        Factors=0
        Applies=0
    end
    methods
        function obj=AlgebraDirectProbe(varargin),obj@mdemat.common.linalg.DirectSolver(varargin{:});end
    end
    methods (Access=protected)
        function factor=factorizeSystem(obj,A),obj.Factors=obj.Factors+1;if obj.FailFactor,error('mdemat:test:FactorFailure','Intentional preparation failure.');end;factor=decomposition(A,'lu');end
        function x=solveFactoredSystem(obj,factor,b),obj.Applies=obj.Applies+1;x=factor\b;end
        function candidate=createCopy(obj),candidate=AlgebraDirectProbe(obj.settings());end
    end
end
