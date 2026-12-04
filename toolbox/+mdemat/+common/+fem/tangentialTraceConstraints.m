function constraints=tangentialTraceConstraints(space,facets,field,options)
%TANGENTIALTRACECONSTRAINTS Prescribe edge/face moments of a Cartesian vector field.
arguments
    space
    facets (1,:) double
    field = zeros(space.NDims,1)
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
if space.Conformity~="Hcurl",error('mdemat:fem:ConstraintConformity','Tangential constraints require Hcurl.');end
[ids,cells,locals]=mdemat.common.fem.internal.boundaryDofs(space,facets);data=[];
for k=1:numel(ids)
    v=space.Element.applyDofs(space.cellGeometry(cells(k)),field,dofs=locals(k));
    if isempty(data),data=zeros(numel(ids),size(v,2),'like',v);end
    data(k,:)=v(1,:);
end
if isempty(data),data=zeros(0,1);end
B=sparse(1:numel(ids),ids,ones(size(ids)),numel(ids),space.NGlobalDofs);
constraints=mdemat.common.fem.internal.makeConstraints(space,B,data,options.tolerance);
end
