function A = laplacianMatrix(plan,options)
%LAPLACIANMATRIX Sparse sum of the direct tensor second derivative factors.
arguments
    plan (1,1) struct
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
[~,~,count]=fdmValidatePlan(plan);fdmBudget(16*(count+1),options.maxBytes);A=sparse(count,count);
for j=1:plan.Grid.NDims
    term=fdmTerm(plan,j,2);D=mdemat.common.fdm.derivativeMatrix(plan,term=term,maxBytes=options.maxBytes);
    fdmBudget(48*(nnz(A)+nnz(D))+16*(count+1),options.maxBytes);A=A+D;
end
end
