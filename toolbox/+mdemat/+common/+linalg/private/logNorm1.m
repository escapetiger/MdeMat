function value = logNorm1(A)
%LOGNORM1 Logarithm of the computed matrix/vector 1-norm without overflow.
%   Scaling by real/imaginary components also handles finite complex entries
%   whose absolute values cannot themselves be represented.
pivot = full(max([abs(real(A(:))); abs(imag(A(:))); 0]));
if pivot == 0
    value = -Inf;
else
    value = log(pivot) + log(norm(A / pivot, 1));
end
end
