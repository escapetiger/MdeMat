function U = curl(plan,V)
%CURL Cartesian curl: scalar in 2-D, vector in 3-D; linear BC part only.
arguments
    plan (1,1) struct
    V double {mustBeFinite}
end
[~,~,count]=fdmValidatePlan(plan);d=plan.Grid.NDims;
if ~ismember(d,[2,3])||size(V,1)~=count||size(V,2)~=d||ndims(V)>3
    error('mdemat:fdm:Shape','Curl requires a two- or three-dimensional N-by-d-by-q field.');
end
q=size(V,3);derivative=@(component,axis) mdemat.common.fdm.applyDerivative(plan, ...
    reshape(V(:,component,:),count,q),term=fdmTerm(plan,axis,1));
if d==2,U=derivative(2,1)-derivative(1,2);
else
    U=zeros(count,3,q,'like',V);
    U(:,1,:)=reshape(derivative(3,2)-derivative(2,3),count,1,q);
    U(:,2,:)=reshape(derivative(1,3)-derivative(3,1),count,1,q);
    U(:,3,:)=reshape(derivative(2,1)-derivative(1,2),count,1,q);
end
end
