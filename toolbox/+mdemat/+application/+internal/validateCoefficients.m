function validateCoefficients(values,shape)
%VALIDATECOEFFICIENTS Accept a finite coefficient matrix on declared field axes.
%   This checks the final physical recovery as well as algebraic candidates.
%   Each equation owner separately certifies its residual and constraints.
if ~isfloat(values)||~ismatrix(values)||~isequal(size(values),shape)||any(~isfinite(values),'all')
    error('mdemat:application:InvalidCandidate', ...
        'Recovered coefficients must be finite and retain the declared DOF-by-field shape.');
end
end
