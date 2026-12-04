function [x,stats]=solveNewton(callback,initial,varargin)
%SOLVENEWTON One-shot NewtonSolver, sharing the concrete method's sole loop.
solver=mdemat.common.optimize.NewtonSolver(varargin{:});
[x,stats]=solver.solve(callback,initial);
end
