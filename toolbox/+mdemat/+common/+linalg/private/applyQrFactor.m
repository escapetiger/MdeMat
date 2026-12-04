function output=applyQrFactor(factor,values)
%APPLYQRFACTOR Pure application of an owner-validated equilibrated QR record.
% The public factor API validates untrusted records before entering here;
% LeastSquaresSolver owns an immutable private record validated by setMatrix.
shape = size(values);
solved = factor.R\(factor.Q'*(reshape(values, factor.Rows, [])./factor.RowScale));
if isvector(factor.Permutation)
    output = zeros(size(solved), 'like', solved);
    output(factor.Permutation, :) = solved;
else
    output = factor.Permutation*solved;
end
output = output./factor.ColumnScale.';
output = reshape(output, [size(output, 1), shape(2:end)]);
end
