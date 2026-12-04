function matrix = barycentricMatrix(nodes,weights,queries,options)
%BARYCENTRICMATRIX Polynomial interpolation map with an explicit memory budget.
%   MATRIX(q,i)=l_i(queries(q)). For multi-axis samples use
%   reshape(MATRIX*reshape(samples,nNodes,[]),[nQueries,fieldShape]).
%   maxBytes includes the retained real matrix plus conservative visible row
%   workspace; input storage and native allocator overhead are excluded.
arguments
    nodes
    weights
    queries
    options.maxBytes (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 256*1024^2
end
[nodes,weights,queries,precision]=validateBarycentric(nodes,weights,queries);
n=numel(nodes); q=numel(queries);
bytes=8; if strcmp(precision,'single'), bytes=4; end
retained=double(n)*double(q)*bytes;
available=options.maxBytes-retained;
block=floor(available/(6*n*bytes));
if retained>options.maxBytes || q>0 && block<1
    error('mdemat:interpolate:MemoryBudget','maxBytes cannot hold the output matrix and one working row.');
end
matrix=zeros(q,n,precision);
for first=1:max(1,block):q
    index=first:min(q,first+block-1);
    matrix(index,:)=barycentricRows(nodes,weights,queries(index));
end
end
