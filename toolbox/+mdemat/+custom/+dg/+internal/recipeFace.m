function face=recipeFace(space,geometry,localFace,degree,partners)
% Paired physical trace points, including the exact periodic translation.
d=space.NDims;e=geometry.CellId;entity=geometry.Entities{d}{localFace};
[xi,w,X,~,jac]=mdemat.common.fem.entityRule(entity,degree);n=entity.Normal;
if dot(n,mean(entity.Vertices,2)-mean(geometry.Vertices,2))<0,n=-n;end
fid=space.Topology.CellEntities{d}(e,localFace);f=space.Topology.Facets;
side=find(f.Cells(fid,:)==e,1);neighbor=f.Cells(fid,3-side);targetX=X;
if neighbor==0&&partners(fid)>0
    other=partners(fid);neighbor=f.Cells(other,1);
    targetX=X+mean(space.Topology.Entities{d}(other).Vertices,2)-mean(entity.Vertices,2);
end
T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=0);V=reshape(T.Values,space.NLocalDofs,[]);U=[];
if neighbor>0
    otherGeometry=space.cellGeometry(neighbor);eta=otherGeometry.Jacobian\(targetX-otherGeometry.Origin);
    T=mdemat.common.fem.cellTabulation(space,eta,elements=neighbor,derivativeOrder=0);U=reshape(T.Values,space.NLocalDofs,[]);
end
if isa(space.Mesh,'mdemat.data.mesh.Grid')
    [~,axis]=max(abs(n));legacyFace=2*axis-double(n(axis)<0);
else
    localVertices=space.Topology.Cells(e,:);legacyFace=find(~ismember(localVertices,entity.VertexIds),1);
end
face=struct('Values',V,'OtherValues',U,'Coordinates',X,'OtherCoordinates',targetX, ...
    'Weights',w*jac,'Normal',n,'Neighbor',neighbor,'FacetId',fid, ...
    'Ratio',1/norm(geometry.Jacobian.'*n),'LocalFace',legacyFace,'ReferenceLocalFace',localFace);
end
