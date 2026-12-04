function [space,field,boundary]=boxCase(item)
%BOXCASE Physical data for the manufactured unit-box PDE studies.
% The field is exp(-t)*(1+.2*prod(sin(2*pi*x_j))). K_jj=j/10,
% rho=1.5 and c=.7. All facet IDs belong to the actual selected Space.
arguments
    item (1,1) struct
end
required={'Dimension','Resolution','Degree','Method','MeshType','Boundary'};
if ~all(isfield(item,required))
    error('mdemat:study:CaseFields','Missing a unit-box discretization field.');
end
validateattributes(item.Dimension,{'double'},{'real','finite','scalar','integer','>=',1,'<=',3});
validateattributes(item.Resolution,{'double'},{'real','finite','scalar','integer','positive'});
validateattributes(item.Degree,{'double'},{'real','finite','scalar','integer','positive'});
method=string(item.Method);kind=string(item.MeshType);condition=string(item.Boundary);
mustBeMember(method,["h1","ldg"]);mustBeMember(kind,["structured","unstructured"]);
mustBeMember(condition,["periodic","dirichlet","neumann","robin","mixed"]);
d=item.Dimension;
meshSeed=7;if isfield(item,'MeshSeed'),meshSeed=item.MeshSeed;end
mesh=mdemat.common.geometry.boxMesh(repmat([0,1],1,d),repmat(item.Resolution,1,d), ...
    type=kind,periodic=condition=="periodic",seed=meshSeed);
if kind=="structured",types=["interval","quadrilateral","hexahedron"];
else,types=["interval","triangle","tetrahedron"];end
if method=="h1",element=mdemat.common.fem.lagrangeElement(types(d),item.Degree);
else,element=mdemat.common.fem.modalElement(types(d),item.Degree);end
space=mdemat.common.fem.Space(mesh,element);
K=diag((1:d)/10);drift=(1:d).'/10;
field=struct('K',K,'Density',1.5,'Reaction',.7,'Drift',drift, ...
    'Value',@(t,X)mdematstudy.manufacturedField(X,t),'NormalFlux',@(t,X)normalFlux(t,X,K), ...
    'EllipticForce',@(X)ellipticForce(X,K,drift), ...
    'DiffusionSource',@(t,X)diffusionSource(t,X,K));
boundary=struct('Type',"mixed",'Dirichlet',[],'Neumann',[],'Robin',[]);
if condition=="periodic",boundary.Type="periodic";return;end
ids=find(space.Topology.Facets.IsBoundary).';
switch condition
    case "dirichlet",boundary.Dirichlet=ids;
    case "neumann",boundary.Neumann=ids;
    case "robin",boundary.Robin=ids;
    case "mixed"
        X=zeros(d,numel(ids));
        for k=1:numel(ids)
            X(:,k)=mean(space.Topology.Entities{d}(ids(k)).Vertices,2);
        end
        boundary.Dirichlet=ids(abs(X(1,:))<1e-12);
        boundary.Neumann=ids(abs(X(1,:)-1)<1e-12);
        boundary.Robin=setdiff(ids,[boundary.Dirichlet,boundary.Neumann],'stable');
end
end
function f=ellipticForce(X,K,drift)
[u,G]=mdematstudy.manufacturedField(X,0);
f=(2*pi)^2*sum(diag(K))*(u-1)+drift.'*G+.7*u;
end
function q=normalFlux(t,X,K)
% Interior Gaussian facet points have a unique box normal; corners do not.
lower=abs(X)<1e-10;upper=abs(X-1)<1e-10;
if any(sum(lower|upper,1)~=1)
    error('mdemat:study:BoundaryNormal','Natural data require interior quadrature points on one box face.');
end
normal=double(upper)-double(lower);
[~,G]=mdematstudy.manufacturedField(X,t);
q=sum(normal.*(K*G),1);
end

function f=diffusionSource(t,X,K)
u=mdematstudy.manufacturedField(X,t);
f=(-1.5+.7)*u+(2*pi)^2*sum(diag(K))*(u-exp(-t));
end
