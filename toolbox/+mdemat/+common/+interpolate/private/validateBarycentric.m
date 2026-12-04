function [nodes,weights,queries,precision] = validateBarycentric(nodes,weights,queries)
%VALIDATEBARYCENTRIC Validate once at the public interpolation boundary.
if ~isfloat(nodes) || ~isreal(nodes) || ~isvector(nodes) || isempty(nodes) || any(~isfinite(nodes),'all')
    error('mdemat:interpolate:Nodes','Nodes must be a nonempty finite real floating-point vector.');
end
if numel(unique(nodes))~=numel(nodes)
    error('mdemat:interpolate:RepeatedNodes','Nodes must be distinct.');
end
if ~isfloat(weights) || ~isreal(weights) || ~isvector(weights) || numel(weights)~=numel(nodes) || ...
        any(~isfinite(weights) | weights==0,'all')
    error('mdemat:interpolate:Weights','Supply finite nonzero polynomial weights for these nodes in the same order.');
end
if ~isfloat(queries) || ~isreal(queries) || ~(isvector(queries) || isempty(queries)) || any(~isfinite(queries),'all')
    error('mdemat:interpolate:Queries','Queries must be a finite real floating-point vector.');
end
precision='double';
if isa(nodes,'single') && isa(weights,'single') && isa(queries,'single'), precision='single'; end
nodes=cast(nodes(:),precision); weights=cast(weights(:),precision); queries=cast(queries(:),precision);
% Polynomial weights are determined only to a common factor. Normalization
% cannot repair an invalid association between weights and nodes.
weights=weights/max(abs(weights));
if any(weights==0)
    error('mdemat:interpolate:UnsupportedWeightRange','Weight normalization loses a nonzero relative weight.');
end
end
