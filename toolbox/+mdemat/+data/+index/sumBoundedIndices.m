function indices = sumBoundedIndices(nDims, maxSum, options)
%SUMBOUNDEDINDICES Ordered positive integer tuples with bounded total sum.
%   M=sumBoundedIndices(d,b,minSum=a,style='F') gives a<=sum(M,2)<=b.
%   Default a=d. Total sums increase first; within each level F sorts by
%   columns d:-1:1, C by columns 1:d. No sorting across degree levels occurs.
arguments
    nDims (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    maxSum (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    options.minSum (1, 1) double {mustBeFinite, mustBeInteger} = nDims
    options.style {mustBeMember(options.style, {'F', 'C'})} = 'F'
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
lower = options.minSum;
assert(lower >= nDims && maxSum >= lower && maxSum < flintmax, ...
    'mdemat:data:index:sumBoundedIndices:InvalidInput', ...
    'Require d<=minSum<=maxSum<flintmax.');
limit = floor(options.maxBytes/(32*nDims));
assert(limit >= 1 && maxSum-lower+1 <= limit, ...
    'mdemat:data:index:sumBoundedIndices:CapacityExceeded', ...
    'Estimated index expansion exceeds maxBytes.');
count = 0;
for total = lower:maxSum
    levelCount = combination(total-1, nDims-1, limit-count);
    count = count+levelCount;
end
indices = zeros(count, nDims);
if nDims == 1
    indices(:, 1) = (lower:maxSum).';
    return;
end
position = 0;
for total = lower:maxSum
    dividers = nchoosek(1:total-1, nDims-1);
    level = [dividers(:, 1), diff(dividers, 1, 2), total-dividers(:, end)];
    if strcmp(options.style, 'F')
        level = sortrows(level, nDims:-1:1);
    else
        level = sortrows(level, 1:nDims);
    end
    rows = size(level, 1);
    indices(position+(1:rows), :) = level;
    position = position+rows;
end
end

function value = combination(n, k, limit)
% Count compositions without allocating nchoosek's selection matrix.
k = min(k, n-k);
value = 1;
for index = 1:k
    value = round(value*((n-k+index)/index));
    assert(isfinite(value) && value <= limit && value <= flintmax, ...
        'mdemat:data:index:sumBoundedIndices:CapacityExceeded', ...
        'Estimated index expansion exceeds maxBytes or exact integer range.');
end
assert(value <= limit, 'mdemat:data:index:sumBoundedIndices:CapacityExceeded', ...
    'Estimated index expansion exceeds maxBytes.');
end
