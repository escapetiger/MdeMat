function V = laplacian(plan,U)
%LAPLACIAN Sum direct second derivatives, not divergence(gradient(U)).
arguments
    plan (1,1) struct
    U (:,:) double {mustBeFinite}
end
[~,~,count]=fdmValidatePlan(plan);
if size(U,1)~=count,error('mdemat:fdm:Shape','Field has the wrong row count.');end
V=zeros(size(U),'like',U);
for j=1:plan.Grid.NDims,V=V+mdemat.common.fdm.applyDerivative(plan,U,term=fdmTerm(plan,j,2));end
end
