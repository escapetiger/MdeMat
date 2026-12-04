function weights = barycentricWeights(nodes)
%BARYCENTRICWEIGHTS Polynomial Lagrange weights on distinct real nodes.
%   W(i) is proportional to 1/prod(X(i)-X(j),j~=i). A common nonzero
%   multiplier is immaterial. The output preserves node order and precision.
%   Scaled coordinates and logarithms avoid intermediate product overflow.
%   Unrepresentable relative weights are rejected, never silently set to zero.
if ~isfloat(nodes) || ~isreal(nodes) || ~isvector(nodes) || isempty(nodes) || any(~isfinite(nodes),'all')
    error('mdemat:interpolate:Nodes','Nodes must be a nonempty finite real floating-point vector.');
end
x=double(nodes(:)); n=numel(x);
if numel(unique(x))~=n
    error('mdemat:interpolate:RepeatedNodes','Polynomial interpolation requires distinct nodes.');
end
if n==1, weights=ones(size(nodes),'like',nodes); return; end
scale=max(abs(x));
z=x/scale;
if numel(unique(z))~=n
    error('mdemat:interpolate:IllConditionedNodes','Coordinate scaling cannot resolve these nodes.');
end
logWeights=zeros(n,1); signs=ones(n,1);
for i=1:n
    differences=z(i)-z([1:i-1,i+1:n]);
    signs(i)=prod(sign(differences));
    logWeights(i)=-sum(log(abs(differences)));
end
weights=cast(signs.*exp(logWeights-max(logWeights)),'like',nodes);
if any(weights==0 | ~isfinite(weights))
    error('mdemat:interpolate:UnsupportedWeightRange','Relative polynomial weights exceed the output precision range.');
end
weights=reshape(weights,size(nodes));
end
