function A = sparseFromTriplets(triplets, m, n)
%SPARSEFROMTRIPLETS Coalesce valid COO entries without implicit thresholding.
%   A = sparseFromTriplets(T,M,N) represents
%       A(i,j) = sum(T(q,3), q with T(q,1)=i and T(q,2)=j).
%   Duplicate coordinates sum through native sparse. Legitimate small values
%   are retained; numerical pruning is a separate explicit owner decision.
%   Coordinates must be positive integers within M-by-N. Producers remove
%   their own preallocation sentinels before calling this public converter.
%   Supported numeric payloads are converted to native double sparse storage.
arguments
    triplets {mustBeNumeric}
    m (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative}
    n (1, 1) {mustBeNumeric, mustBeReal, mustBeFinite, mustBeInteger, mustBeNonnegative}
end
if ~ismatrix(triplets) || size(triplets, 2) ~= 3 || m > flintmax || n > flintmax
    error('mdemat:linalg:TripletShape', 'Supply an N-by-3 COO table and exact matrix dimensions.');
end
indices = triplets(:, 1:2);
if any(imag(indices) ~= 0, 'all')
    error('mdemat:linalg:TripletIndices', 'COO indices must be real.');
end
indices = real(indices);
if any(~isfinite(indices) | indices < 1 | indices ~= fix(indices), 'all') || ...
        any(indices(:, 1) > m) || any(indices(:, 2) > n)
    error('mdemat:linalg:TripletIndices', 'COO indices must reference the prescribed matrix shape.');
end
if any(~isfinite(triplets(:, 3)))
    error('mdemat:linalg:TripletValues', 'COO values must be finite.');
end
A = sparse(double(indices(:, 1)), double(indices(:, 2)), double(triplets(:, 3)), double(m), double(n));
end
