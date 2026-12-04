function groups=cellComponents(space)
% Mesh connectivity, independent of the FE pressure/flux numbering.
n=space.NMeshElements;parent=1:n;f=space.Topology.Facets.Cells;
for k=1:size(f,1)
    if f(k,2)==0,continue;end
    a=f(k,1);while parent(a)~=a,a=parent(a);end
    b=f(k,2);while parent(b)~=b,b=parent(b);end
    parent(b)=a;
end
for k=1:n,a=k;while parent(a)~=a,a=parent(a);end;parent(k)=a;end
u=unique(parent,'stable');groups=cell(1,numel(u));for k=1:numel(u),groups{k}=find(parent==u(k));end
end
