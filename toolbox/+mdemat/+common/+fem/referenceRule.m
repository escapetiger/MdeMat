function [xi,w] = referenceRule(cellType,polynomialDegree)
%REFERENCERULE Positive polynomial-exact Gaussian rules, weights in reference units.
% The tensor rule is exact through polynomialDegree in every coordinate.
% Simplex rules use a Duffy transform, including its polynomial Jacobian.
arguments
    cellType
    polynomialDegree (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative}
end
t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims;
count=max(1,ceil((polynomialDegree+d)/2));
assert(count<=512&&count^d<=2e6,'mdemat:fem:QuadratureBudget', ...
    'Reference quadrature exceeds the explicit point or one-dimensional eigensystem budget.');
if t.Type=="simplex"
    n=max(1,ceil((polynomialDegree+d)/2));
    [z,a]=gauss(n,0,1); [u,w]=tensorProduct(z,a,d);
    xi=zeros(d,size(u,2)); factor=ones(1,size(u,2));
    for j=1:d
        xi(j,:)=factor.*u(j,:);
        if j<d
            w=w.*(1-u(j,:)).^(d-j);
            factor=factor.*(1-u(j,:));
        end
    end
else
    n=max(1,ceil((polynomialDegree+1)/2));
    [z,a]=gauss(n,-0.5,0.5); [xi,w]=tensorProduct(z,a,d);
end
end

function [x,w]=gauss(n,a,b)
if n==1
    x=(a+b)/2; w=b-a; return
end
j=(1:n-1).'; beta=j./sqrt(4*j.^2-1);
[V,L]=eig(diag(beta,1)+diag(beta,-1),'vector');
[x,order]=sort(L); w=2*(V(1,order).^2);
x=((b-a)*x.'/2)+(a+b)/2; w=(b-a)*w/2;
end

function [x,w]=tensorProduct(z,a,d)
n=numel(z); x=zeros(d,n^d); w=ones(1,n^d);
for j=1:d
    ids=mod(floor((0:n^d-1)/n^(j-1)),n)+1;
    x(j,:)=z(ids); w=w.*a(ids);
end
end
