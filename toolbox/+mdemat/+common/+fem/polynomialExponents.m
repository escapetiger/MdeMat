function exponents = polynomialExponents(ndims,degree,kind)
%POLYNOMIALEXPONENTS Nonnegative total-degree P or coordinate-degree Q indices.
arguments
    ndims (1,1) double {mustBeFinite,mustBeInteger,mustBePositive}
    degree (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative}
    kind (1,1) string = "P"
end
n=(degree+1)^ndims;
assert(isfinite(n)&&n*ndims<=2e6,'mdemat:fem:PolynomialBudget', ...
    'Polynomial index generation exceeds the explicit entry budget.');
exponents=zeros(n,ndims);
for j=1:ndims
    exponents(:,j)=mod(floor((0:n-1)'/(degree+1)^(j-1)),degree+1);
end
if upper(kind)=="P"
    exponents=exponents(sum(exponents,2)<=degree,:);
elseif upper(kind)~="Q"
    error('mdemat:fem:PolynomialKind','Polynomial kind must be P or Q.');
end
[~,order]=sortrows([sum(exponents,2),exponents]); exponents=exponents(order,:);
end
