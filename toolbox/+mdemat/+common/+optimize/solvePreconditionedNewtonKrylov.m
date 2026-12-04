function [x,stats]=solvePreconditionedNewtonKrylov(callback,initial,varargin)
%SOLVEPRECONDITIONEDNEWTONKRYLOV One-shot PreconditionedNewtonKrylovSolver, sharing the concrete method's sole loop.
solver=mdemat.common.optimize.PreconditionedNewtonKrylovSolver(varargin{:});
[x,stats]=solver.solve(callback,initial);
end
