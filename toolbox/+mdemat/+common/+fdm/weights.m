function [W,certificate] = weights(x0,x,orders,options)
%WEIGHTS Fornberg weights at arbitrary distinct real nodes.
%   W(:,k) differentiates at X0 to ORDERS(k). The polynomial moments are
%   sum(W(:,k).*(x-x0).^r)=factorial(r)*(r==orders(k)), r=0:numel(x)-1.
%   Coordinates are scaled by a common binary exponent BEFORE subtraction.
%   The certificate measures normalized local moments, not a PDE error bound.
arguments
    x0 (1,1) double {mustBeReal,mustBeFinite}
    x (:,1) double {mustBeReal,mustBeFinite}
    orders (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
s=numel(x);
if s==0 || isempty(orders) || any(orders>=s)
    error('mdemat:fdm:DerivativeOrder','Each derivative order must be smaller than a nonempty stencil.');
end
m=max(orders); fdmBudget(8*(s*(m+1)+8*s+numel(orders)*s),options.maxBytes);
if numel(unique(x))~=s
    error('mdemat:fdm:DuplicateNodes','Stencil nodes must be distinct.');
end
if s==1
    W=ones(1,numel(orders));
    certificate=struct('PolynomialDegree',0,'MomentResiduals',zeros(1,numel(orders)), ...
        'ScaledWeightNorm1',ones(1,numel(orders)),'MinimumSeparation',Inf);
    return
end
largest=max(abs([x;x0]));
if largest==0, exponent=0; else, [~,exponent]=log2(largest); end
y=pow2(x,-exponent)-pow2(x0,-exponent);
h=max(abs(y));
if h==0 || any(y==0 & x~=x0)
    error('mdemat:fdm:UnresolvableNodes','Local coordinate differences cannot be resolved after binary scaling.');
end
z=y/h;
if numel(unique(z))~=s
    error('mdemat:fdm:UnresolvableNodes','The scaled stencil contains indistinguishable nodes.');
end
[~,permutation]=sort(abs(z),'ascend'); zSorted=z(permutation);
C=zeros(s,m+1); C(1,1)=1; c1=1; c4=zSorted(1);
for i=2:s
    last=min(i-1,m); c2=1; c5=c4; c4=zSorted(i);
    for j=1:i-1
        c3=zSorted(i)-zSorted(j); c2=c2*c3;
        if j==i-1
            for k=last:-1:1
                C(i,k+1)=c1*(k*C(i-1,k)-c5*C(i-1,k+1))/c2;
            end
            C(i,1)=-c1*c5*C(i-1,1)/c2;
        end
        for k=last:-1:1
            C(j,k+1)=(c4*C(j,k+1)-k*C(j,k))/c3;
        end
        C(j,1)=c4*C(j,1)/c3;
    end
    c1=c2;
end
if ~allfinite(C)
    error('mdemat:fdm:UnstableStencil','Normalized Fornberg recurrence overflowed; choose a better separated stencil.');
end
normalized=zeros(s,numel(orders)); normalized(permutation,:)=C(:,orders+1);
[hFraction,hExponent]=log2(h); physicalExponent=exponent+hExponent;
W=zeros(size(normalized));
for k=1:numel(orders)
    w=normalized(:,k); nonzero=w~=0;
    [fraction,power]=log2(abs(w(nonzero)));
    % Combine mantissa and exponent only at the final operation. This also
    % handles a physical stencil diameter larger than realmax.
    magnitude=pow2(fraction/hFraction^orders(k),power-orders(k)*physicalExponent);
    if any(~isfinite(magnitude) | magnitude==0)
        error('mdemat:fdm:UnrepresentableWeights','Required nonzero derivative coefficients are outside double range.');
    end
    W(nonzero,k)=sign(w(nonzero)).*magnitude;
end
moments=zeros(s,numel(orders));
for r=0:s-1
    exact=zeros(1,numel(orders)); exact(orders==r)=factorial(r);
    moments(r+1,:)=abs((z.^r).'*normalized-exact)./max(1,abs(exact));
end
if ~allfinite(moments)
    error('mdemat:fdm:UnstableStencil','Normalized polynomial moment diagnostics exceeded double range.');
end
certificate=struct('PolynomialDegree',s-1,'MomentResiduals',moments, ...
    'ScaledWeightNorm1',sum(abs(normalized),1), ...
    'MinimumSeparation',min(diff(sort(z))));
end
