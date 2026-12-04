function closure = ghostClosure(x,b,alpha,beta,options)
%GHOSTCLOSURE Polynomial extension satisfying alpha*u+beta*dn(u)=g.
%   A degree-p polynomial is determined by p nearest real samples and one
%   outward-normal Robin condition. Eext/Bext include the identity real rows
%   and the insertion permutation. No inverse or normal equations are used.
arguments
    x (:,1) double {mustBeReal,mustBeFinite}
    b (1,1) double {mustBeReal,mustBeFinite}
    alpha (1,1) double {mustBeReal,mustBeFinite}
    beta (1,1) double {mustBeReal,mustBeFinite}
    options.side (1,1) string {mustBeMember(options.side,["lower","upper"])}
    options.ghostNodes (:,1) double {mustBeReal,mustBeFinite}
    options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
n=numel(x);g=options.ghostNodes;p=options.polynomialDegree;
normal=2*(options.side=="upper")-1;
if isempty(x)||any(diff(x)<=0)||isempty(g)||numel(unique(g))~=numel(g)|| ...
        (alpha==0&&beta==0)||any(normal*(x-b)>0)||any(normal*(g-b)<=0)
    error('mdemat:fdm:InvalidClosure','Samples must lie inside and ghosts strictly outside the specified boundary.');
end
fdmBudget(8*(5*(p+1)^2+4*(n+numel(g))*(p+1)),options.maxBytes);
[~,near]=sort(abs(x-b),'ascend');
% A boundary nodal value and a pure Dirichlet condition are the same datum.
if beta==0,near(x(near)==b)=[];end
if numel(near)<p,error('mdemat:fdm:ClosureWidth','Insufficient independent real samples for the requested closure degree.');end
selected=near(1:p);allNodes=[x(selected);g];
[~,exponent]=log2(max(abs([allNodes;b])));
y=pow2(allNodes,-exponent)-pow2(b,-exponent);scale=max(abs(y));
if scale==0,error('mdemat:fdm:UnresolvableNodes','Closure coordinates are unresolvable.');end
[frac,power]=log2(scale);physicalExponent=exponent+power;
t=y/scale;
M=zeros(p+1,p+1);
for degree=0:p,M(1:p,degree+1)=t(1:p).^degree;end
normalDerivative=pow2((normal*beta)/frac,-physicalExponent);
rowScale=max(abs([alpha,normalDerivative]));
if ~isfinite(rowScale)||rowScale==0||(beta~=0&&normalDerivative==0)|| ...
        (alpha~=0&&alpha/rowScale==0)
    error('mdemat:fdm:UnrepresentableClosure','The scaled Robin condition cannot be represented.');
end
M(end,1)=alpha/rowScale;M(end,2)=normalDerivative/rowScale;
[Q,R]=qr(M,0);
rankTolerance=128*eps*norm(R,Inf);
if any(abs(diag(R))<=rankTolerance)||rcond(R)<128*eps
    error('mdemat:fdm:SingularClosure','The selected polynomial closure is singular or numerically unresolved; choose other samples or boundary rows.');
end
T=zeros(numel(g),p+1);for degree=0:p,T(:,degree+1)=t(p+1:end).^degree;end
extension=T*(R\Q');B=extension(:,end)/rowScale;E=extension(:,1:p);
if ~allfinite([E,B])
    error('mdemat:fdm:UnrepresentableClosure','Polynomial extension coefficients are nonfinite.');
end
[source,permutation]=sort([x;g]);
rowIds=repmat((1:numel(g)).',1,p);columnIds=repmat(selected(:).',numel(g),1);
unsortedE=[speye(n);sparse(rowIds(:),columnIds(:),E(:),numel(g),n)];
unsortedB=[sparse(n,1);sparse(B)];
Eext=unsortedE(permutation,:);Bext=unsortedB(permutation,:);
[~,physical]=ismember(x,source);[~,ghost]=ismember(g,source);
closure=struct('Version',1,'Eext',Eext,'Bext',Bext,'PhysicalRowIds',physical, ...
    'GhostRowIds',ghost,'SourceNodes',source,'BoundaryOrdering',options.side, ...
    'Boundary',b,'Alpha',alpha,'Beta',beta,'SelectedIndices',selected, ...
    'Certificate',struct('PolynomialDegree',p,'Rank',p+1,'ReciprocalCondition',rcond(R), ...
    'ReconstructionResidual',norm(extension*M-T,Inf),'BoundaryRowScale',rowScale));
end
