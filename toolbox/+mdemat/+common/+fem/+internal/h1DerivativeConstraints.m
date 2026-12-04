function c=h1DerivativeConstraints(space,facets,jet,tolerance)
% Cubic Hermite scalar traces impose tangential jets, never normal jets.
mdemat.common.fem.internal.boundaryDofs(space,facets);d=space.NDims;
B=sparse(0,space.NGlobalDofs);data=[];f=space.Topology.Facets;
for fid=facets
    e=f.Cells(fid,1);geom=space.cellGeometry(e);ent=geom.Entities{d}{f.LocalFaces(fid,1)};ix=space.dofIndices(e);
    T=mdemat.common.fem.cellTabulation(space,ent.ReferenceVertices,elements=e,derivativeOrder=1);
    for a=1:size(ent.Vertices,2)
        X=reshape(ent.Vertices(:,a),d,1,1);v=sample(jet,'Value',X,d);g=sample(jet,'Gradient',X,d);
        append(T.Values(:,1,a).',v);
        basis=reshape(T.Gradients(:,1,:,a),space.NLocalDofs,d);
        for j=1:d-1,append((basis*ent.TangentFrame(:,j)).',ent.TangentFrame(:,j).'*g);end
    end
    if d==3
        [xi,w,X]=mdemat.common.fem.entityRule(ent,2*space.Element.EmbeddedSuperdegree+4);
        T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=0);F=sample(jet,'Value',reshape(X,d,size(X,2),1),d);
        append(reshape(T.Values,space.NLocalDofs,[])*(w(:)/sum(w)),(w(:).'/sum(w))*F.');
    end
end
if isempty(data),data=zeros(0,1);end
c=mdemat.common.fem.internal.makeConstraints(space,B,data,tolerance);
    function append(row,rhs)
        if isempty(data)&&size(B,1)==0,data=zeros(0,numel(rhs),'like',rhs);end
        if size(data,2)~=numel(rhs),error('mdemat:fem:BoundaryJet','Boundary field counts differ.');end
        z=sparse(1,space.NGlobalDofs);z(ix)=reshape(row,1,[]);B(end+1,:)=z;data(end+1,:)=reshape(rhs,1,[]);
    end
end
function value=sample(jet,name,X,d)
nq=size(X,2);
if isstruct(jet)
    if ~isfield(jet,name),error('mdemat:fem:MissingJet','A Hermite boundary trace needs an explicit %s.',name);end
    source=jet.(name);
elseif name=="Value"
    source=jet;
elseif isnumeric(jet)
    value=zeros(d,size(jet,2));
    return
else
    error('mdemat:fem:MissingJet','A Hermite boundary trace needs an explicit Gradient.');
end
if name=="Value"
    F=mdemat.common.fem.internal.sourceValues(source,X,1);value=reshape(F,nq,[]).';return
end
if isa(source,'function_handle'),value=source(X);else,value=source;end
if ~isnumeric(value)||any(~isfinite(value(:))),error('mdemat:fem:BoundaryJet','Boundary jets must be finite numeric values.');end
value=reshape(value,d,[]);
end
