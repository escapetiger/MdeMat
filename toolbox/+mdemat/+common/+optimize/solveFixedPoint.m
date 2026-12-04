function [x,stats]=solveFixedPoint(callback,initial,varargin)
%SOLVEFIXEDPOINT One-shot FixedPointSolver, sharing the concrete method's sole loop.
solver=mdemat.common.optimize.FixedPointSolver(varargin{:});
[x,stats]=solver.solve(callback,initial);
end
