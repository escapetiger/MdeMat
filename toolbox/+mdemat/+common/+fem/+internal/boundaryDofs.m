function [ids,cells,locals]=boundaryDofs(space,facets)
f=space.Topology.Facets;
if any(~isfinite(facets))||any(facets~=fix(facets))||any(facets<1|facets>numel(f.IsBoundary))||any(~f.IsBoundary(facets))
    error('mdemat:fem:BoundaryFacet','Constraints require exterior facet IDs.');
end
ids=[];cells=[];locals=[];recipe=space.Element.Recipe;d=space.NDims;
for fid=facets
    e=f.Cells(fid,1);g=space.cellGeometry(e);face=g.Entities{d}{f.LocalFaces(fid,1)};
    for j=1:space.NLocalDofs
        dof=recipe.Dofs(j);ent=g.Entities{dof.EntityDimension+1}{dof.EntityIndex};
        if dof.EntityDimension<d&&all(ismember(ent.VertexIds,face.VertexIds))
            index=space.dofIndices(e);ids(end+1)=index(j);cells(end+1)=e;locals(end+1)=j;
        end
    end
end
[ids,ix]=unique(ids,'stable');cells=cells(ix);locals=locals(ix);
end
