function solver=restoreSolver(record,A,options)
%RESTORESOLVER Rebuild builtin policy or an explicitly supplied trusted type.
arguments
    record (1,1) struct
    A=[]
    options.prototype=[]
end
[policy,identity]=mdemat.common.linalg.restoreSolverPolicy(record,prototype=options.prototype);
if ~isempty(options.prototype)
    prototype=options.prototype;
    if ~isa(prototype,'mdemat.common.linalg.LinearSolver')||isempty(identity)||~isequaln(mdemat.common.linalg.linearPolicyData(prototype.identity()),identity)
        error('mdemat:linalg:PolicyIdentity','The supplied prototype does not match the saved exact method.');
    end
    solver=prototype.cloneConfiguration();if ~isempty(A),solver.setLhs(A);end
else
    solver=mdemat.common.linalg.createLinearSolver(A,policy);
    if ~isempty(identity)&&~isequaln(mdemat.common.linalg.linearPolicyData(solver.identity()),identity)
        error('mdemat:linalg:PolicyIdentity','Unknown concrete method requires its explicitly supplied trusted prototype.');
    end
end
end
