function c=interpolateField(space,field,options)
%INTERPOLATEFIELD Apply canonical physical duals to a field or analytic jet.
% Derivative elements require explicit Gradient/Hessian callbacks in FIELD.
arguments
    space
    field
    options.elements (1,:) double = 1:space.NMeshElements
    options.tolerance (1,1) double {mustBePositive} = 1e-9
end
ids=mdemat.common.fem.internal.selection(space,options.elements);c=[];seen=false(space.NGlobalDofs,1);
for k=1:numel(ids)
    e=ids(k);v=space.Element.applyDofs(space.cellGeometry(e),field);
    if isempty(c),c=zeros(space.NGlobalDofs,size(v,2),'like',v);end
    if size(v,1)~=space.NLocalDofs||size(v,2)~=size(c,2),error('mdemat:fem:Interpolation','Dual result has invalid dimensions.');end
    ix=space.dofIndices(e);shared=seen(ix);
    if any(shared)&&norm(c(ix(shared),:)-v(shared,:),'fro')>options.tolerance*max(1,norm(v,'fro'))
        error('mdemat:fem:IncompatibleTrace','Field duals disagree on a shared mesh entity.');
    end
    c(ix,:)=v;seen(ix)=true;
end
if isempty(c),c=zeros(space.NGlobalDofs,1);end
end
