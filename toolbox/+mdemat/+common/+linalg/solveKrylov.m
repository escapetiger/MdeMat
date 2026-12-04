function [x,report]=solveKrylov(A,b,options)
%SOLVEKRYLOV One-shot concrete Krylov method with original-equation report.
arguments
    A
    b {mustBeFloat,mustBeFinite,mustBeMatrix}
    options.method (1,1) string = "gmres"
    options.tol (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 1e-8
    options.absoluteTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.maxIter (1,1) double {mustBeFinite,mustBeInteger,mustBePositive} = 200
    options.restart (1,1) double {mustBeFinite,mustBeInteger,mustBePositive} = 30
    options.M1 = []
    options.M2 = []
    options.left = []
    options.right = []
    options.variableRight (1,1) logical = false
    options.initial = []
    options.operatorNormBound double {mustBeReal,mustBeFinite,mustBeScalarOrEmpty,mustBeNonnegative} = []
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 268435456
end
policy=options;policy.preconditioner="none";
mustBeMember(lower(options.method),["gmres","fgmres","pcg","minres","symmlq","bicgstab","bicgstabl","cgs","tfqmr"]);
solver=mdemat.common.linalg.createLinearSolver([],policy);
solver.setLhs(A);solver.setRhs(b);
[x,report]=solver.solve(failOnFailure=false);
end
