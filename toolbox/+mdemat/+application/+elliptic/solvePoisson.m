function [solution, report] = solvePoisson(problem, space, options)
%SOLVEPOISSON Solve a scalar Poisson problem in an explicit DG space.
%   [S,R] = solvePoisson(P,V,method="ldg") assembles and solves the mixed
%   system from docs/mathematics/elliptic.md (P2-P6). method="pdg" eliminates
%   the gradient before solving and then reconstructs every gradient column.
%   S.U is Nx-by-1 and S.Q is Nx-by-d, with Q=+grad(U). S/R are plain records
%   and retain no space, state, visualization, exact-reference or file handles.
%   Sample coefficients explicitly with V.eval(xRef,S.U) and V.eval(xRef,S.Q).
%   runtime=struct(...) opts into assembly/solve/finalization stage reporting.
%   Static solves have no physical time fraction or estimated remaining time.
arguments
    problem (1, 1) struct
    space mdemat.common.fem.Space
    options.method (1, 1) string {mustBeMember(options.method, ["ldg", "pdg"])} = "ldg"
    options.penaltyType (2, 2) cell = {'boundary', 'right'; 'left', ''}
    options.residualTolerance (1, 1) double {mustBeReal, mustBeFinite, mustBePositive} = 1e-10
    options.compatibilityTolerance (1, 1) double {mustBeReal, mustBeFinite, mustBeNonnegative} = 1e-10
    options.runtime (1, 1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
end
solver=mdemat.application.elliptic.createPoissonSolver(space,method=options.method, ...
    penaltyType=options.penaltyType,residualTolerance=options.residualTolerance, ...
    compatibilityTolerance=options.compatibilityTolerance);
[solution,report]=solver.solve(problem,runtime=options.runtime);
end
