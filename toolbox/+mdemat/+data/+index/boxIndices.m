function indices = boxIndices(nDims, maxIdx, options)
%BOXINDICES Ordered one-based integer tuples in an inclusive rectangular box.
%   M=boxIndices(d,upper,minIdx=lower,style='F') returns rows with lower<=M<=upper.
%   Scalar bounds expand across d axes. F varies axis 1 fastest, C the last.
%   maxBytes bounds estimated expansion storage before allocation.
arguments
    nDims (1, 1) double {mustBeFinite, mustBeInteger, mustBePositive}
    maxIdx (1, :) double {mustBeFinite, mustBeInteger, mustBePositive}
    options.minIdx (1, :) double {mustBeFinite, mustBeInteger, mustBePositive} = 1
    options.style {mustBeMember(options.style, {'F', 'C'})} = 'F'
    options.maxBytes (1, 1) double {mustBeFinite, mustBePositive} = 256*1024^2
end
assert(nDims <= floor(options.maxBytes/32), ...
    'mdemat:data:index:boxIndices:CapacityExceeded', 'The dimension exceeds maxBytes.');
lower = options.minIdx;
upper = maxIdx;
if isscalar(lower), lower = repmat(lower, 1, nDims); end
if isscalar(upper), upper = repmat(upper, 1, nDims); end
assert(numel(lower) == nDims && numel(upper) == nDims && ...
    all(upper >= lower) && all(upper <= flintmax), ...
    'mdemat:data:index:boxIndices:InvalidInput', ...
    'Bounds must have d entries and satisfy 1<=lower<=upper<=flintmax.');
mapper = mdemat.data.index.MultiIndexer(shape=upper-lower+1, style=options.style);
indices = mapper.generate(maxBytes=options.maxBytes)+lower-1;
end
