classdef AlgebraPnkProbe < mdemat.common.optimize.PreconditionedNewtonKrylovSolver
    properties (SetAccess=private)
        Applications=0
    end
    methods
        function obj=AlgebraPnkProbe(varargin),obj@mdemat.common.optimize.PreconditionedNewtonKrylovSolver(varargin{:});end
    end
    methods (Access=protected)
        function value=applyPreconditioner(obj,varargin)
            obj.Applications=obj.Applications+1;
            value=applyPreconditioner@mdemat.common.optimize.PreconditionedNewtonKrylovSolver(obj,varargin{:});
        end
        function candidate=createCopy(obj),candidate=AlgebraPnkProbe(obj.Options);end
    end
end
