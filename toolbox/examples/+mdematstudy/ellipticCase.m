function [record,report]=ellipticCase(item,index)
%ELLIPTICCASE One anisotropic elliptic drift/reaction study sample.
% -div(K grad u)+b.grad u+c*u=f uses the smooth field in boxCase.
% RECORD retains physical samples, not a Space, solver or assembled matrix.
arguments
    item (1,1) struct
    index (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive}
end
[space,field,boundary]=mdematstudy.boxCase(item);
problem=mdemat.application.elliptic.ellipticProblem(field.EllipticForce, ...
    coefficient=field.K,reaction=field.Reaction,drift=field.Drift, ...
    boundaryType=boundary.Type,dirichletFacets=boundary.Dirichlet,dirichlet=@(X)field.Value(0,X), ...
    neumannFacets=boundary.Neumann,neumann=@(X)field.NormalFlux(0,X), ...
    robinFacets=boundary.Robin,robinCoefficient=1,robin=@(X)field.NormalFlux(0,X)+field.Value(0,X));
[solution,report]=mdemat.application.elliptic.solveElliptic(problem,space, ...
    quadratureDegree=2*item.Degree+6);
record=mdematstudy.sampleBoxCase(space,solution.U,0,0,item,index,field.Value);
end
