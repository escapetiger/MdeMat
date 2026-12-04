function coordinates=samplingCoordinates(space,nodes,elements)
% Map each cell's own reference domain, including centered simplex intervals.
d=space.NDims;nq=size(nodes,2);coordinates=zeros(d,nq,numel(elements));
% Only these exact owners certify Grid's centered diagonal affine map.
% Native Grid constructors normalize their stored axes to double. Derived
% Space/Mesh/Geometry stages and nonstandard reference domains stay below.
if strcmp(class(space),'mdemat.common.fem.Space')&& ...
        strcmp(class(space.Mesh),'mdemat.data.mesh.Grid')&& ...
        strcmp(class(space.Element.Geometry),'mdemat.data.geometry.Orthotope')&& ...
        isa(nodes,'double')&&~issparse(nodes)&&ismatrix(nodes)&&size(nodes,1)==d&& ...
        isreal(nodes)&&allfinite(nodes)&&d<=3
    geometry=space.Element.Geometry;recipe=space.Element.Recipe;mesh=space.Mesh;
    axes=mesh.AffineAxes;
    if isempty(axes),doubleAxes=all(cellfun(@(x)isa(x,'double'),mesh.Vertices));
    else,doubleAxes=isa([axes.Lower,axes.Upper,axes.Spacing],'double');end
    canonical=isequal(geometry.Lower,-.5*ones(1,d))&&isequal(geometry.Upper,.5*ones(1,d));
    if ~isempty(recipe)
        v=recipe.ReferenceVertices;
        canonical=canonical&&isa(v,'double')&&~issparse(v)&& ...
            isequal(min(v,[],2),-.5*ones(d,1))&&isequal(max(v,[],2),.5*ones(d,1));
    end
    % Output storage is unchanged. Bound the additional coordinate product,
    % result and selected-axis/index workspaces to an 8 MiB array model.
    batch=floor(8*1024^2/max(1,16*d*nq+64*d));
    if canonical&&doubleAxes&&batch>=1
        for first=1:batch:numel(elements)
            selected=first:min(first+batch-1,numel(elements));
            coordinates(:,:,selected)=reshape(mesh.collocate(nodes,elements(selected)),d,nq,[]);
        end
        coordinates=reshape(coordinates,d,[]);return
    end
end
for k=1:numel(elements)
    g=space.cellGeometry(elements(k));coordinates(:,:,k)=g.Origin+g.Jacobian*nodes;
end
coordinates=reshape(coordinates,d,[]);
end
