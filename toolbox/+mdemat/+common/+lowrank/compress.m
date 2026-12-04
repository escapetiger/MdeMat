function [F, report] = compress(U, S, V, options)
%COMPRESS Weighted QR/small-core SVD compression without dense expansion.
%   Error is the discarded norm of the represented matrix, not its PDE error.
arguments
    U {mustBeA(U, 'double'), mustBeFinite}
    S {mustBeA(S, 'double'), mustBeFinite}
    V {mustBeA(V, 'double'), mustBeFinite}
    options.LeftMetric = []
    options.RightMetric = []
    options.Axes (1, 2) string = ["row", "column"]
    options.RelativeTolerance (1, 1) double {mustBeReal,mustBeNonnegative,mustBeFinite} = 1e-10
    options.AbsoluteTolerance (1, 1) double {mustBeReal,mustBeNonnegative,mustBeFinite} = 0
    options.MaxRank (1, 1) double {mustBeReal,mustBeNonnegative} = Inf
    options.MinRank (1, 1) double {mustBeReal,mustBeNonnegative,mustBeInteger,mustBeFinite} = 0
end
if ~ismatrix(U) || ~ismatrix(S) || ~ismatrix(V) || ...
        size(U, 2) ~= size(S, 1) || size(V, 2) ~= size(S, 2)
    error('mdemat:lowrank:Shape', 'Inner factor dimensions must match the core.');
end
if isnan(options.MaxRank) || isfinite(options.MaxRank) && fix(options.MaxRank) ~= options.MaxRank
    error('mdemat:lowrank:RankBounds', 'MaxRank must be an integer or Inf.');
end
limit = min([size(U, 1), size(V, 1), options.MaxRank]);
if isnan(limit) || fix(limit) ~= limit || options.MinRank > limit
    error('mdemat:lowrank:RankBounds', 'Rank limits must be ordered nonnegative integers.');
end
[U,S,V]=rangeBalancedFactors(U,S,V);
[Qx, Rx] = mdemat.common.linalg.weightedQr(U, options.LeftMetric);
[Qv, Rv] = mdemat.common.linalg.weightedQr(V, options.RightMetric);
[W, D, Z] = svd(full(balancedCore(Rx,S,Rv')), 'econ'); % Only the small core is dense.
sigma = diag(D);
if options.MinRank > numel(sigma)
    error('mdemat:lowrank:RankBounds', 'MinRank exceeds the available factor subspaces.');
end

% Accumulate normalized tails with hypot: neither sigma.^2 underflow nor
% overflow may turn a discarded field into a false zero-error certificate.
scale = max([sigma;0]);
tails = zeros(numel(sigma)+1,1);
if scale > 0
    for index=numel(sigma):-1:1
        tails(index)=hypot(tails(index+1),sigma(index)/scale);
    end
    threshold=max(options.AbsoluteTolerance/scale,options.RelativeTolerance*tails(1));
else
    threshold=0;
end
k = find(tails <= threshold, 1) - 1;
if isempty(k), k = numel(sigma); end
k = min([max(k, options.MinRank), limit, numel(sigma)]);
F = mdemat.data.lowrank.MatrixFactors(Qx * W(:, 1:k), D(1:k, 1:k), ...
    Qv * Z(:, 1:k), LeftMetric=options.LeftMetric, RightMetric=options.RightMetric, ...
    Axes=options.Axes);
normF = scale*tails(1);
discarded = scale*tails(k + 1);
relative = 0;
if tails(1) > 0, relative = tails(k+1)/tails(1); end
report = struct('Rank', k, 'InputNorm', normF, 'DiscardedNorm', discarded, ...
    'RelativeDiscardedNorm', relative, 'ToleranceMet', tails(k+1) <= threshold, ...
    'RankLimitReached', k == limit && tails(k+1) > threshold, ...
    'ErrorScope','Computed SVD tail of this represented operation; excludes floating roundoff and PDE/time error');
end
