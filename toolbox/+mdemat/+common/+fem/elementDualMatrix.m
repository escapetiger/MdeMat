function [dual,constraints] = elementDualMatrix(recipe,geometry)
%ELEMENTDUALMATRIX Physical canonical duals applied to mapped candidates.
% Bell appends three independent physical normal-trace P4 constraints.
jet=struct('Value',@(xi) candidateValues(recipe,geometry,xi), ...
    'Gradient',@(xi) candidateGradients(recipe,geometry,xi), ...
    'Hessian',@(xi) candidateHessians(recipe,geometry,xi),'ReferenceCoordinates',true);
dual=mdemat.common.fem.applyElementDofs(recipe,geometry,jet);
nc=size(recipe.Coefficients,3); constraints=zeros(0,nc);
if string(recipe.Constraints)~="bell", return; end
constraints=zeros(3,nc);
for e=1:3
    entity=geometry.Entities{2}{e};
    [xi,w,~,s]=mdemat.common.fem.entityRule(entity,8);
    [~,G]=mdemat.common.fem.elementCandidateTabulation(recipe,geometry,xi,1);
    normal=zeros(nc,numel(w));
    for a=1:2, normal=normal+entity.Normal(a)*reshape(G(:,1,a,:),nc,numel(w)); end
    L4=70*s.^4-15*s.^2+3/8;
    constraints(e,:)=normal*(w.*L4).';
end
end

function V=candidateValues(r,g,xi)
v=mdemat.common.fem.elementCandidateTabulation(r,g,xi,0);
V=reshape(permute(v,[2,3,1]),r.ValueShape,size(xi,2),1,size(v,1));
end

function G=candidateGradients(r,g,xi)
[~,v]=mdemat.common.fem.elementCandidateTabulation(r,g,xi,1);
G=reshape(permute(v,[2,3,4,1]),r.ValueShape,size(xi,1),size(xi,2),1,size(v,1));
end

function H=candidateHessians(r,g,xi)
[~,~,v]=mdemat.common.fem.elementCandidateTabulation(r,g,xi,2);
H=reshape(permute(v,[2,3,4,5,1]),r.ValueShape,size(xi,1),size(xi,1),size(xi,2),1,size(v,1));
end
