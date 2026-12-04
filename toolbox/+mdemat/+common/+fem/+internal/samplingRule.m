function [nodes,weights]=samplingRule(space,counts)
% Positive Gaussian tensor/Duffy-Jacobi rules, including exact simplex volume.
d=space.NDims;t=mdemat.data.mesh.referenceCell(space.Element.CellType);
nq=prod(counts);u=zeros(d,nq);weights=ones(1,nq);stride=1;
for a=1:d
    if t.Type=="simplex",[z,w]=jacobi(counts(a),d-a);
    else,[z,w]=mdemat.common.fem.referenceRule("interval",2*counts(a)-1);end
    ix=mod(floor((0:nq-1)/stride),counts(a))+1;
    u(a,:)=z(ix);weights=weights.*w(ix);stride=stride*counts(a);
end
if t.Type=="simplex"
    nodes=zeros(size(u));factor=ones(1,nq);
    for a=1:d
        nodes(a,:)=factor.*u(a,:);
        if a<d,factor=factor.*(1-u(a,:));end
    end
    if isempty(space.Element.Recipe)
        v=space.Element.Geometry.Vertices;A=v(:,2:end)-v(:,1);
        nodes=v(:,1)+A*nodes;weights=weights*abs(det(A));
    end
else
    box=space.Element.Geometry.BBox;lo=box(1:2:end);width=box(2:2:end)-lo;
    nodes=lo+width.*(u+0.5);weights=weights*prod(width);
end
end

function [nodes,weights]=jacobi(n,alpha)
% Gauss-Jacobi for (1-u)^alpha du on [0,1]. Its zeroth moment is
% 1/(alpha+1), so even one-point tetrahedral sampling has the true volume.
if n==1,nodes=1/(alpha+2);weights=1/(alpha+1);return;end
k=(0:n-1).';diagonal=zeros(n,1);den=(2*k+alpha).*(2*k+alpha+2);
valid=den~=0;diagonal(valid)=-alpha^2./den(valid);
k=(1:n-1).';
off=2./(2*k+alpha).*sqrt(k.^2.*(k+alpha).^2./((2*k+alpha-1).*(2*k+alpha+1)));
[V,L]=eig(diag(diagonal)+diag(off,1)+diag(off,-1),'vector');
[nodes,order]=sort(L);nodes=(nodes.'/2)+0.5;
weights=(V(1,order).^2)/(alpha+1);
end
