function [values,gradients,hessians] = elementCandidateTabulation(recipe,geometry,xi,derivativeOrder)
%ELEMENTCANDIDATETABULATION Affine identity/Piola mapped polynomial candidates.
% Candidate axes match polynomialTabulation. Piola uses signed determinant.
[vr,gr,hr]=mdemat.common.fem.polynomialTabulation( ...
    recipe.Exponents,recipe.Coefficients,xi,derivativeOrder);
d=size(xi,1); nv=recipe.ValueShape; nc=size(vr,1); nq=size(xi,2);
J=geometry.Jacobian; B=J\eye(d); delta=det(J);
if abs(delta)<=realmin || any(~isfinite(J(:)))
    error('mdemat:fem:DegenerateCell','Cell Jacobian must be nonsingular and finite.');
end
switch string(recipe.MappingKind)
    case "contravariantPiola", M=J/delta;
    case "covariantPiola", M=B.';
    otherwise, M=eye(nv);
end
if size(M,1)~=nv || size(vr,2)~=nv
    error('mdemat:fem:ValueShape','Candidate components do not match element value shape.');
end
values=zeros(nc,nv,nq,'like',vr);
gradients=zeros(nc,nv,d,nq,'like',vr);
hessians=zeros(nc,nv,d,d,nq,'like',vr);
for a=1:nv
    for i=1:nv
        values(:,a,:)=values(:,a,:)+M(a,i)*vr(:,i,:);
        if derivativeOrder<1, continue; end
        for b=1:d
            for j=1:d
                gradients(:,a,b,:)=gradients(:,a,b,:)+M(a,i)*B(j,b)*gr(:,i,j,:);
                if derivativeOrder<2, continue; end
                for c=1:d
                    for k=1:d
                        hessians(:,a,b,c,:)=hessians(:,a,b,c,:)+ ...
                            M(a,i)*B(j,b)*B(k,c)*hr(:,i,j,k,:);
                    end
                end
            end
        end
    end
end
end
