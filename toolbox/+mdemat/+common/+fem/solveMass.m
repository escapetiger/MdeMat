function [c,report]=solveMass(space,b,options)
%SOLVEMASS Solve the assembled global mass equation; no shared-row averaging.
arguments
    space
    b (:,:) {mustBeNumeric,mustBeFinite}
    options.coefficient = 1
    options.quadratureDegree = []
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
if size(b,1)~=space.NGlobalDofs,error('mdemat:fem:CoefficientShape','Mass RHS requires one row per global dual.');end
M=mdemat.common.fem.assembleMass(space,space,coefficient=options.coefficient,quadratureDegree=options.quadratureDegree);
solver=mdemat.common.linalg.DirectSolver(method="direct",preconditioner="none",tol=options.tolerance);
[c,report]=solver.solve(A=M,b=b);
if ~report.converged,error('mdemat:fem:MassSolve','Mass solve failed its residual tolerance.');end
end
