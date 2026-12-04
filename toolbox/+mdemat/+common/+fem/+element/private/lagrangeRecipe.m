function recipe = lagrangeRecipe(cellType,degree,options)
%LAGRANGEELEMENT Simplex Pp or tensor Qp nodal elements, p=0,...,4.
% H1 uses barycentric equispaced simplex / tensor Gauss-Lobatto nodes.
% p=0 and tensor Gauss nodes require conformity="L2".
arguments
    cellType
    degree (1,1) double {mustBeInteger,mustBeNonnegative}
    options.conformity (1,1) string = "H1"
    options.nodeSet (1,1) string = "auto"
end
if degree>4, error('mdemat:fem:Degree','Lagrange degree must be between zero and four.'); end
t=mdemat.data.mesh.referenceCell(cellType); d=t.NDims;
conformity=string(options.conformity);
if ~any(conformity==["H1","L2"]) || (degree==0 && conformity~="L2")
    error('mdemat:fem:Conformity','Scalar degree zero is L2; nodal conformity must be H1 or L2.');
end
nodes=lower(options.nodeSet);
if nodes=="auto"
    if t.Type=="simplex", nodes="equispaced"; else, nodes="lobatto"; end
end
if ~any(nodes==["equispaced","lobatto","gauss"]) || ...
        (t.Type=="simplex" && nodes~="equispaced") || (nodes=="gauss" && conformity~="L2")
    error('mdemat:fem:NodeSet','This node set is incompatible with the cell or conformity.');
end
r=mdemat.common.fem.elementRecipe(t.CellType,"Lagrange",degree,conformity);
r.DualVariant=nodes;
if degree==0
    q=mdemat.common.fem.elementDof(d,1,1,"value",d);
    if t.Type=="simplex", q.EntityCoordinates=ones(d,1)/(d+1); else, q.EntityCoordinates=zeros(d,1); end
    r.Dofs=q;
elseif nodes=="gauss"
    [z,~]=mdemat.common.fem.referenceRule("interval",2*degree+1);
    points=productPoints(z,d);
    for j=1:size(points,2)
        q=mdemat.common.fem.elementDof(d,1,j,"value",d); q.EntityCoordinates=points(:,j);
        r.Dofs(end+1,1)=q;
    end
else
    if nodes=="lobatto", z=lobatto(degree); else, z=linspace(-0.5,0.5,degree+1); end
    for k=0:d
        for e=1:numel(t.Entities{k+1})
            if k==0
                points=zeros(0,1);
            elseif t.Type=="simplex"
                alpha=compositions(degree,k+1);
                points=alpha(:,2:end).'/degree;
                if k==1, points=points-0.5; end
            else
                points=productPoints(z(2:end-1),k);
            end
            for j=1:size(points,2)
                q=mdemat.common.fem.elementDof(k,e,j,"value",d); q.EntityCoordinates=points(:,j);
                r.Dofs(end+1,1)=q;
            end
        end
    end
end
r.NDofs=numel(r.Dofs);
recipe=r;
end

function z=lobatto(p)
switch p
    case 1, z=[-0.5,0.5];
    case 2, z=[-0.5,0,0.5];
    case 3, z=[-1,-1/sqrt(5),1/sqrt(5),1]/2;
    case 4, z=[-1,-sqrt(3/7),0,sqrt(3/7),1]/2;
end
end

function x=productPoints(z,d)
n=numel(z); x=zeros(d,n^d);
for j=1:d
    ids=mod(floor((0:n^d-1)/max(1,n)^(j-1)),max(1,n))+1;
    x(j,:)=z(ids);
end
end

function a=compositions(p,n)
if p<n, a=zeros(0,n); return; end
if n==1, a=p; return; end
a=zeros(0,n);
for j=1:p-n+1
    tail=compositions(p-j,n-1); a=[a;[repmat(j,size(tail,1),1),tail]]; %#ok<AGROW>
end
end
