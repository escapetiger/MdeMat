function constraints=dirichletConstraints(space,facets,value,options)
%DIRICHLETCONSTRAINTS Essential scalar H1/CR trace duals.
arguments
    space
    facets (1,:) double
    value = 0
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
if space.Element.ValueShape~=1||ismember(space.Conformity,["H2","nonconformingH2","Hdiv","Hcurl","L2"])
    error('mdemat:fem:ConstraintConformity','Use the trace constraint constructor appropriate to this space.');
end
if any(string({space.Element.Recipe.Dofs.Kind})=="derivative")
    constraints=mdemat.common.fem.internal.h1DerivativeConstraints(space,facets,value,options.tolerance);return
end
[ids,cells,locals]=mdemat.common.fem.internal.boundaryDofs(space,facets);data=[];
for k=1:numel(ids)
    v=space.Element.applyDofs(space.cellGeometry(cells(k)),value,dofs=locals(k));
    if isempty(data),data=zeros(numel(ids),size(v,2),'like',v);end
    data(k,:)=v(1,:);
end
if isempty(data),data=zeros(0,1);end
B=sparse(1:numel(ids),ids,ones(size(ids)),numel(ids),space.NGlobalDofs);
constraints=mdemat.common.fem.internal.makeConstraints(space,B,data,options.tolerance);
end
