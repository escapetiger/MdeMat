function [solver,selection]=createLinearSolver(A,varargin)
%CREATELINEARSOLVER Choose an actual method at a matrix-binding boundary.
% Auto without A remains a plain policy in its caller; no AutoSolver exists.
policy=mdemat.common.linalg.linearSolverPolicy(varargin{:});requested=policy.method;method=requested;reason="explicit method";
if method=="auto"
    if ~isfloat(A)||~ismatrix(A)||isempty(A)||size(A,1)~=size(A,2)||~allfinite(A)
        error('mdemat:linalg:UnresolvedAutoPolicy','Auto selection requires the actual finite square matrix.');
    end
    if nnz(A)<=policy.nnzTh,method="direct";reason="nnz threshold";
    elseif ishermitian(A)&&all(real(diag(A))>0)&&all(real(diag(A))>sum(abs(A),2)-abs(diag(A)))
        method="pcg";reason="Hermitian positive strictly diagonally dominant matrix";
    else
        method="gmres";reason="nnz threshold selects iteration";
    end
end
policy.method=method;
switch method
    case "direct",solver=mdemat.common.linalg.DirectSolver(policy);
    case "gmres",solver=mdemat.common.linalg.GmresSolver(policy);
    case "pcg",solver=mdemat.common.linalg.PcgSolver(policy);
    case "fgmres",solver=mdemat.common.linalg.FlexibleGmresSolver(policy);
    case "minres",solver=mdemat.common.linalg.MinresSolver(policy);
    case "symmlq",solver=mdemat.common.linalg.SymmlqSolver(policy);
    case "bicgstab",solver=mdemat.common.linalg.BicgstabSolver(policy);
    case "bicgstabl",solver=mdemat.common.linalg.BicgstablSolver(policy);
    case "cgs",solver=mdemat.common.linalg.CgsSolver(policy);
    case "tfqmr",solver=mdemat.common.linalg.TfqmrSolver(policy);
end
original=policy;original.method=requested;
runtime=struct('Name',{},'Kind',{},'Size',{});
for key={'M1','M2','left','right','initial'}
    value=original.(key{1});
    if ~isempty(value),runtime(end+1)=struct('Name',key{1},'Kind',class(value),'Size',size(value));end %#ok<AGROW>
    original=rmfield(original,key{1});
end
% Reports carry static policy and runtime descriptions, never model closures
% or a second copy of a potentially large preconditioner/initial array.
selection=struct('RequestedMethod',requested,'Method',method,'SelectedClass',class(solver),'Reason',reason, ...
    'OriginalPolicy',original,'RuntimeInputs',runtime);
solver.bindSelection(selection);if ~isempty(A),solver.setLhs(A);end
end
