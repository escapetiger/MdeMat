function plan=boundaryFacePlan(space,localFace)
%BOUNDARYFACEPLAN Canonical facets for a DG reference-face label.
% Geometry/Flux face labels may differ from canonical entity ordering.
% Match by the reference support plane, then use canonical facet incidence.
topology=space.Mesh.topology(); reference=topology.Reference;
if isa(space.Element.Geometry,'mdemat.data.geometry.Simplex')
    vertices=space.Element.Geometry.Faces{localFace};
    canonicalFace=find(cellfun(@(ids)isequal(sort(ids),sort(vertices)), ...
        reference.Entities{space.NDims}),1);
else
    normal=space.Element.Geometry.OutwardNormals(:,localFace);
    scores=zeros(1,numel(reference.Entities{space.NDims}));
    for j=1:numel(scores)
        ids=reference.Entities{space.NDims}{j};
        scores(j)=normal.'*mean(reference.Vertices(:,ids),2);
    end
    [~,canonicalFace]=max(scores);
end
facets=space.Mesh.facetIncidence();
ids=find(facets.IsBoundary & facets.LocalFaces(:,1)==canonicalFace);
[cells,order]=sort(facets.Cells(ids,1)); ids=ids(order);
plan=struct('Elements',cells,'FacetIds',ids,'Normals',facets.Normals(:,ids), ...
    'DofIndices',space.dofIndices(cells));
end
