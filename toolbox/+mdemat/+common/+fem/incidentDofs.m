function incidence=incidentDofs(space,globalIds)
%INCIDENTDOFS All incident cell/local rows for each requested global dual.
% Offsets delimit entries for each request, including repeated global IDs.
% Cell-local and tensor nodal maps invert only the requested IDs, without
% expanding all mesh cells. Entries retain increasing cell/local row order.
arguments
    space
    globalIds {mustBeNumeric,mustBeReal,mustBeInteger,mustBePositive}
end
assert(all(isfinite(globalIds),'all')&&all(globalIds<=space.NGlobalDofs,'all'), ...
    'mdemat:fem:DofIds','Invalid global DoF IDs.');
globalRows=zeros(0,1);cells=zeros(0,1);local=zeros(0,1);offsets=ones(numel(globalIds)+1,1);
kind=space.DofMap.Kind;
if kind=="entity",allIds=space.dofIndices();end
for k=1:numel(globalIds)
    id=double(globalIds(k));
    if kind=="cellLocal"
        e=1+floor((id-1)/space.NLocalDofs);a=1+mod(id-1,space.NLocalDofs);
    elseif kind=="tensorNodal"
        [e,a]=tensorIncidence(space,id);
    else
        [a,e]=find(allIds==id);
    end
    globalRows=[globalRows;repmat(id,numel(a),1)]; %#ok<AGROW>
    cells=[cells;e(:)];local=[local;a(:)];offsets(k+1)=numel(globalRows)+1; %#ok<AGROW>
end
incidence=struct('GlobalIds',globalRows,'Cells',cells,'LocalDofs',local,'Offsets',offsets);
end
function [cells,local]=tensorIncidence(space,id)
map=space.DofMap;p=map.Degree;shape=map.NodeResolution;d=space.NDims;
stride=[1,cumprod(shape(1:end-1))];rank=mod(floor((id-1)./stride),shape);
resolution=space.Mesh.Resolution;possible=cell(1,d);
for axis=1:d
    q=rank(axis)/p;
    if mod(rank(axis),p)==0&&q>0&&q<resolution(axis),possible{axis}=[q-1,q];
    else,possible{axis}=min(floor(q),resolution(axis)-1);end
end
axes=cell(1,d);[axes{:}]=ndgrid(possible{:});nc=numel(axes{1});multi=zeros(nc,d);
for axis=1:d,multi(:,axis)=axes{axis}(:);end
stride=[1,cumprod(resolution(1:end-1))];cells=1+multi*stride.';
[cells,order]=sort(cells);multi=multi(order,:);local=zeros(nc,1);
for entry=1:nc
    desired=rank-p*multi(entry,:);row=find(all(map.LocalRanks==desired,2));
    assert(isscalar(row),'mdemat:fem:DofMap','Tensor nodal reverse incidence is not unique.');local(entry)=row;
end
end
