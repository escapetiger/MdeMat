function V = gradient(plan,U)
%GRADIENT Linear Cartesian gradient, V(N,dimension,field).
arguments
    plan (1,1) struct
    U (:,:) double {mustBeFinite}
end
[~,~,count]=fdmValidatePlan(plan);d=plan.Grid.NDims;q=size(U,2);
if size(U,1)~=count,error('mdemat:fdm:Shape','Field has the wrong row count.');end
fdmBudget(16*count*d*q,plan.Settings.MaxBytes);V=zeros(count,d,q,'like',U);
for j=1:d,V(:,j,:)=reshape(mdemat.common.fdm.applyDerivative(plan,U,term=fdmTerm(plan,j,1)),count,1,q);end
end
