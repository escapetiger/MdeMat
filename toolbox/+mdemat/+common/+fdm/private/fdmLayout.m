function [axes,shape,count,location,periodic] = fdmLayout(grid,location,periodic,maxBytes)
%FDMLAYOUT Derive all sampling truth from the existing immutable Grid.
if ~isa(grid,'mdemat.data.mesh.Grid')||grid.NDims>3
    error('mdemat:fdm:Grid','FDM requires a one-, two-, or three-dimensional data.mesh.Grid.');
end
if nargin<4,maxBytes=256*1024^2;end
d=grid.NDims;location=string(location);periodic=logical(periodic);
if isscalar(location),location=repmat(location,1,d);end
if isscalar(periodic),periodic=repmat(periodic,1,d);end
if numel(location)~=d||numel(periodic)~=d||any(~ismember(location,["node","cellcenter"]))
    error('mdemat:fdm:Layout','location and periodic must be scalar or one entry per axis.');
end
location=reshape(location,1,d);periodic=reshape(periodic,1,d);
% Count and budget precede affine coordinate expansion. Explicit Grid axes
% are shared by MATLAB copy-on-write; unused location coordinates are absent.
shape=grid.Resolution+(location=="node" & ~periodic);count=prod(shape);
if count>flintmax,error('mdemat:fdm:Capacity','Tensor sample count exceeds exact indexing capacity.');end
fdmBudget(16*sum(grid.Resolution+1)+16*sum(shape),maxBytes);
vertices={};centers={};
if any(location=="node"),vertices=grid.Vertices;end
if any(location=="cellcenter"),centers=grid.Centroids;end
axes=cell(1,d);
for j=1:d
    if location(j)=="node"
        axes{j}=vertices{j}(:);
        if periodic(j)
            axes{j}(end)=[];
        end
    else
        axes{j}=centers{j}(:);
    end
end
end
