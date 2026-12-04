function [values,info] = barycentric(nodes,weights,samples,queries,options)
%BARYCENTRIC Evaluate a polynomial interpolant without a full query matrix.
%   SAMPLES has node-by-field axes; arbitrary trailing axes are preserved.
%   Complex samples are allowed. Queries occupy the first output axis.
%   WEIGHTS must be generated for these exact ordered nodes (a common nonzero
%   scale is allowed). Arbitrary rational-interpolation weights are not valid.
%   maxWorkBytes bounds conservative visible row workspace, excluding output,
%   input storage and native matrix-multiplication workspace.
arguments
    nodes
    weights
    samples
    queries
    options.maxWorkBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 64*1024^2
end
[nodes,weights,queries,precision]=validateBarycentric(nodes,weights,queries);
n=numel(nodes); q=numel(queries);
if ~isfloat(samples) || size(samples,1)~=n || any(~isfinite(samples),'all')
    error('mdemat:interpolate:Samples','Use finite floating-point samples with one node on each first-axis row.');
end
if isa(samples,'double'), precision='double'; end
nodes=cast(nodes,precision); weights=cast(weights,precision); queries=cast(queries,precision);
fieldShape=size(samples); fieldShape=fieldShape(2:end);
samples=reshape(cast(samples,precision),n,[]);
values=zeros(q,size(samples,2),'like',samples);
lebesgue=0;
bytes=8; if strcmp(precision,'single'), bytes=4; end
block=floor(options.maxWorkBytes/(6*n*bytes));
if q>0 && block<1
    error('mdemat:interpolate:MemoryBudget','maxWorkBytes cannot hold one interpolation row.');
end
for first=1:max(1,block):q
    index=first:min(q,first+block-1);
    rows=barycentricRows(nodes,weights,queries(index));
    values(index,:)=rows*samples;
    if nargout>1, lebesgue=max(lebesgue,max(sum(abs(rows),2))); end
end
if any(~isfinite(values),'all')
    error('mdemat:interpolate:ValueRange','Interpolated values exceed the output precision range.');
end
values=reshape(values,[q,fieldShape]);
if nargout>1
    info=struct('Method','polynomial-barycentric','MaximumSampledLebesgue',lebesgue, ...
        'Queries',q,'Nodes',n,'Precision',precision,'MaxWorkBytes',options.maxWorkBytes);
end
end
