function U = divergence(plan,V)
%DIVERGENCE Linear sum of directional derivatives of Cartesian components.
arguments
    plan (1,1) struct
    V double {mustBeFinite}
end
[~,~,count]=fdmValidatePlan(plan);d=plan.Grid.NDims;
if size(V,1)~=count||size(V,2)~=d||ndims(V)>3,error('mdemat:fdm:Shape','Vector field must be N-by-d-by-q.');end
q=size(V,3);U=zeros(count,q,'like',V);
for j=1:d,U=U+mdemat.common.fdm.applyDerivative(plan,reshape(V(:,j,:),count,q),term=fdmTerm(plan,j,1));end
end
