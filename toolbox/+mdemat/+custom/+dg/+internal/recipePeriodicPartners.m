function partners=recipePeriodicPartners(space,bcType)
% Canonical facet pairing from structured incidence or explicit simplex pairs.
f=space.Topology.Facets;nf=numel(f.IsBoundary);partners=zeros(nf,1);
if string(bcType)~="periodic",return;end
boundary=find(f.IsBoundary);d=space.NDims;
if isa(space.Mesh,'mdemat.data.mesh.Grid')
    entities=space.Topology.Entities{d};lookup=containers.Map('KeyType','char','ValueType','double');
    for id=boundary.',lookup(key(entities(id).VertexIds))=id;end
    resolution=space.Mesh.Resolution;stride=[1,cumprod(resolution(1:end-1)+1)];
    for id=boundary.'
        [~,axis]=max(abs(f.Normals(:,id)));direction=sign(f.Normals(axis,id));
        translated=entities(id).VertexIds-direction*resolution(axis)*stride(axis);k=key(translated);
        if ~isKey(lookup,k),error('mdemat:dg:PeriodicPairing','A structured boundary facet has no translated partner.');end
        partners(id)=lookup(k);
    end
elseif isa(space.Mesh,'mdemat.data.mesh.Triangulation')
    canonical=vertcat(f.VertexIds{:});[found,native]=ismember(sort(canonical,2),sort(space.Mesh.Faces,2),'rows');
    if ~all(found),error('mdemat:dg:PeriodicPairing','Canonical and native simplex facets differ.');end
    inverse=zeros(size(native));inverse(native)=1:numel(native);
    for id=boundary.'
        target=find(space.Mesh.FaceToFaceTable(native(id),:));
        if numel(target)~=1,error('mdemat:dg:PeriodicPairing','A periodic simplex boundary requires one explicitly paired translated facet.');end
        partners(id)=inverse(target);
    end
else,error('mdemat:dg:PeriodicPairing','Unsupported mesh periodic topology.');end
if any(partners(boundary)==boundary)||any(partners(partners(boundary))~=boundary)
    error('mdemat:dg:PeriodicPairing','Periodic facet pairing must be reversible and have no self pairs.');
end
end
function value=key(ids)
value=sprintf('%d,',sort(ids));
end
