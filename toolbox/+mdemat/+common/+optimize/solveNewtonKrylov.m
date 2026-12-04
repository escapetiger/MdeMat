function [x,stats]=solveNewtonKrylov(callback,initial,varargin)
%SOLVENEWTONKRYLOV One-shot NewtonKrylovSolver, sharing the concrete method's sole loop.
solver=mdemat.common.optimize.NewtonKrylovSolver(varargin{:});
[x,stats]=solver.solve(callback,initial);
end
