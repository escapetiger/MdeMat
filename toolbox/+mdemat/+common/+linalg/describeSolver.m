function record=describeSolver(solver)
%DESCRIBESOLVER Closed numeric method configuration, without live factors/code.
% Runtime inverse actions and decomposition inputs are role placeholders.
% They can be restored only from an explicitly supplied trusted prototype.
if ~isa(solver,'mdemat.common.linalg.LinearSolver')
    error('mdemat:linalg:InvalidPolicy','Expected a concrete linear solver.');
end
[identity,a]=mdemat.common.linalg.linearPolicyData(solver.identity());
[policy,b]=mdemat.common.linalg.linearPolicyData(solver.settings());
ids=["direct","gmres","pcg","fgmres","minres","symmlq","bicgstab","bicgstabl","cgs","tfqmr"];
names=["Direct","Gmres","Pcg","FlexibleGmres","Minres","Symmlq","Bicgstab","Bicgstabl","Cgs","Tfqmr"];
index=find(ids==solver.Method,1);expected="mdemat.common.linalg."+names(index)+"Solver";
record=struct('Format','mdemat.linearSolverPolicy','Version',2,'Identity',identity, ...
    'Policy',policy,'RequiresPrototype',a||b||string(class(solver))~=expected);
end
