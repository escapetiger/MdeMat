function [values,gradients,hessians] = polynomialTabulation(exponents,coefficients,xi,derivativeOrder)
%POLYNOMIALTABULATION Evaluate numeric scalar/vector polynomial candidates.
% coefficients: nmonomial x nvalue x ncandidate; output candidate first:
% values nc x nv x nq; gradients nc x nv x d x nq;
% Hessians nc x nv x d x d x nq (including both mixed entries).
arguments
    exponents double
    coefficients {mustBeNumeric}
    xi double
    derivativeOrder (1,1) double {mustBeInteger,mustBeNonnegative} = 2
end
d=size(exponents,2); nm=size(exponents,1); nq=size(xi,2);
if size(xi,1)~=d || ~isreal(xi) || size(coefficients,1)~=nm || derivativeOrder>2 || ...
        any(~isfinite(xi(:))) || any(exponents(:)<0) || any(mod(exponents(:),1)~=0)
    error('mdemat:fem:PolynomialShape','Invalid polynomial coordinates, exponents or derivative order.');
end
nv=size(coefficients,2); nc=size(coefficients,3);
C=reshape(coefficients,nm,nv*nc);
values=convert(C,monomials(exponents,xi),nc,nv,nq);
gradients=zeros(nc,nv,d,nq,'like',full(coefficients([])));
hessians=zeros(nc,nv,d,d,nq,'like',full(coefficients([])));
if derivativeOrder<1, return; end
for a=1:d
    e=exponents; factor=e(:,a); e(:,a)=max(0,e(:,a)-1);
    gradients(:,:,a,:)=reshape(convert(C,monomials(e,xi).*factor,nc,nv,nq),nc,nv,1,nq);
    if derivativeOrder<2, continue; end
    for b=1:d
        ee=e; factor2=factor.*ee(:,b); ee(:,b)=max(0,ee(:,b)-1);
        hessians(:,:,a,b,:)=reshape(convert(C,monomials(ee,xi).*factor2,nc,nv,nq),nc,nv,1,1,nq);
    end
end
end

function M=monomials(e,x)
M=ones(size(e,1),size(x,2));
for a=1:size(e,2), M=M.*(x(a,:).^e(:,a)); end
end

function V=convert(C,M,nc,nv,nq)
V=permute(reshape(full(C.'*M),nv,nc,nq),[2,1,3]);
end
