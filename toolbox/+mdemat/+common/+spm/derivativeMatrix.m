function [D,targetBasis]=derivativeMatrix(basis,multiIndex)
%DERIVATIVEMATRIX Exact coefficient differentiation in certified 1-D families.
%   D maps source coefficients to target coefficients; physical Maxwell-
%   Hermite differentiation raises the retained maximum degree. The analytic
%   certificate applies to the exact builtin definition; a derived recurrence
%   is not certified by its parent type. Specialized spectral spaces override
%   coefficientDerivative and createDerivativeSpace for their own definition.
arguments
    basis (1,1) mdemat.data.function.Function
    multiIndex (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
end
assert(basis.NDims==1 && isscalar(multiIndex),'mdemat:spm:UnsupportedDerivative', ...
    'Coefficient derivatives currently require one input coordinate.');
r=multiIndex(1); n=basis.NCodims;
targetBasis=basis;
if r==0
    assert(n<=2^22,'mdemat:spm:OutputBudget','Identity derivative exceeds the sparse output budget.');
    D=speye(n);
    return;
end
if strcmp(class(basis),'mdemat.data.function.MaxwellHermiteBasis') %#ok<STISA> A parent type does not certify a changed mathematical definition.
    assert(n<=2^22 && n+r<=2^22,'mdemat:spm:OutputBudget', ...
        'Physical Hermite derivative exceeds the sparse output budget.');
    targetBasis=mdemat.data.function.MaxwellHermiteBasis(1,basis.Order+r,basis.Temperature);
    degrees=(0:n-1).';
    logarithms=0.5*(gammaln(degrees+r+1)-gammaln(degrees+1)-r*log(basis.Temperature));
    assert(all(logarithms<=log(realmax) & logarithms>=log(realmin*eps)), ...
        'mdemat:spm:DerivativeRange','The required coefficient derivative is not representable.');
    D=sparse((1:n)+r,1:n,(-1)^r*exp(logarithms),n+r,n);
    return
end
if strcmp(class(basis),'mdemat.data.function.FourierBasis') %#ok<STISA> A parent type does not certify a changed mathematical definition.
    assert(n<=2^22,'mdemat:spm:OutputBudget','Fourier derivative exceeds the sparse output budget.');
    frequencies=1:basis.MaxDegree;
    span=basis.Upper-basis.Lower;
    if isfinite(span), fundamental=2*pi/span;
    else, fundamental=pi/(basis.Upper/2-basis.Lower/2);
    end
    omega=frequencies*fundamental;
    A=sparse([2*frequencies,2*frequencies+1], ...
        [2*frequencies+1,2*frequencies],[omega,-omega],n,n);
elseif strcmp(class(basis),'mdemat.data.function.HermiteBasis') %#ok<STISA> A parent type does not certify a changed mathematical definition.
    assert(n<=2^22,'mdemat:spm:OutputBudget','Hermite derivative exceeds the sparse output budget.');
    if r>=n, D=sparse(n,n); return; end
    values=1:n-1;
    if basis.IsNormalized, values=sqrt(values); end
    A=sparse(1:n-1,2:n,values,n,n);
elseif strcmp(class(basis),'mdemat.data.function.LegendreBasis') %#ok<STISA> A parent type does not certify a changed mathematical definition.
    assert(n*n<=2^25,'mdemat:spm:OutputBudget','Polynomial derivative exceeds the explicit matrix budget.');
    A=zeros(n);
    for degree=1:n-1
        j=(degree-1):-2:0;
        values=2*j+1;
        if basis.IsNormalized, values=values.*sqrt((2*degree+1)./(2*j+1)); end
        A(j+1,degree+1)=values;
    end
elseif strcmp(class(basis),'mdemat.data.function.ChebyshevBasis') %#ok<STISA> A parent type does not certify a changed mathematical definition.
    assert(n*n<=2^25,'mdemat:spm:OutputBudget','Polynomial derivative exceeds the explicit matrix budget.');
    A=zeros(n);
    for degree=1:n-1
        j=(degree-1):-2:0;
        values=2*degree*ones(size(j)); values(j==0)=degree;
        if basis.IsNormalized, values(j==0)=sqrt(2)*values(j==0); end
        A(j+1,degree+1)=values;
    end
else
    error('mdemat:spm:UnsupportedDerivative','This basis has no certified coefficient derivative.');
end
D=sparse(A)^r;
assert(all(isfinite(nonzeros(D))),'mdemat:spm:DerivativeRange', ...
    'The required coefficient derivative is not representable.');
end
