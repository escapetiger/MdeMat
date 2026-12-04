function data = quadratureData(nodes, weights)
%QUADRATUREDATA Finite real signed quadrature functional as ordinary values.
%   Q = quadratureData(X,W) represents sum_q W(q)*g(X(:,q)). X is dc-by-N;
%   W has N entries and is returned as a row. Points and signed/zero weights
%   retain their order and multiplicity. Empty data is the zero functional.
%   This constructor promises neither positivity, normalization nor accuracy.
%   The caller declares the coordinate chart, target measure and whether W
%   already contains a geometric Jacobian. dc need not be ambient dimension.
%
%   See also mdemat.data.sample.fieldSamples.
arguments
    nodes {mustBeFloat, mustBeReal, mustBeFinite}
    weights {mustBeFloat, mustBeReal, mustBeFinite}
end
if ~ismatrix(nodes) || (size(nodes, 2) > 0 && size(nodes, 1) == 0) || ...
        (~isempty(weights) && ~isvector(weights)) || numel(weights) ~= size(nodes, 2)
    error('mdemat:sample:QuadratureShape', ...
        'Supply dc-by-N nodes and one real weight per point.');
end
data = struct('Nodes', nodes, 'Weights', reshape(weights, 1, []));
end
