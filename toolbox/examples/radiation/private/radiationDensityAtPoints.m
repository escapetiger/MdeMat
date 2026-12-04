function values = radiationDensityAtPoints(state,points)
%RADIATIONDENSITYATPOINTS Evaluate the FE density on a physical slice.
% At a shared face, use the arithmetic mean of the incident traces. This is
% a visualization convention, independent of the numerical flux.
location=mdemat.common.geometry.locatePoints(state.XDisc.Mesh,points);
assert(~any(location.Outside),'mdemat:examples:RadiationSlice','Slice points must lie inside the mesh.');
contributions=zeros(size(location.Cells));
for cellId=unique(location.Cells)
    selected=location.Cells==cellId;
    contributions(selected)=state.density(location.ReferenceCoordinates(:,selected),EI=cellId).';
end
count=accumarray(location.PointIndices.',1,[size(points,2),1]);
values=accumarray(location.PointIndices.',contributions.',[size(points,2),1])./count;
values=values.';
end
