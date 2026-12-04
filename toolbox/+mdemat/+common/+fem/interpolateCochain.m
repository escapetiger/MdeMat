function c = interpolateCochain(space,field,options)
%INTERPOLATECOCHAIN Compatible canonical moment interpolation, k=0,1.
%   H1 P_(k+1)/Q_(k+1) uses vertex values and lower-degree entity moments,
%   then converts to the Space's ordinary nodal coefficients. Hcurl N1_k
%   and Hdiv RT_k use their canonical integral duals. L2 P_k/Q_k uses cell
%   moments, returning coefficients in its existing identity-mapped basis.
%   FIELD is a components-first callback or Value jet, as in interpolateField.
%   This construction requires sufficiently smooth input and affine cells.
arguments
    space
    field
    options.elements (1,:) double = 1:space.NMeshElements
    options.tolerance (1,1) double {mustBePositive} = 1e-9
end
r=space.Element.Recipe;
if isempty(r), error('mdemat:fem:CochainSpace','Cochain interpolation requires a recipe element.'); end
if r.Conformity=="Hdiv"||r.Conformity=="Hcurl"
    if ~any(r.Family==["RaviartThomas","NedelecFirst"])||~ismember(r.Degree,[0,1])
        error('mdemat:fem:CochainSpace','Compatible vector interpolation supports RT_k and N1_k, k=0,1.');
    end
    c=mdemat.common.fem.interpolateField(space,field,elements=options.elements,tolerance=options.tolerance);
    return
end
topology=mdemat.data.mesh.referenceCell(r.CellType); d=topology.NDims;
if r.Conformity=="H1"&&r.Family=="Lagrange"&&ismember(r.Degree,[1,2])
    k=r.Degree-1; dofs=repmat(mdemat.common.fem.elementDof(0,1,1,"value",d),0,1);
    for entity=1:numel(r.Entities{1})
        dofs(end+1,1)=mdemat.common.fem.elementDof(0,entity,1,"value",d); %#ok<AGROW>
    end
    if k==1
        if topology.Type=="tensor", maxdim=d; else, maxdim=1; end
        for dim=1:maxdim
            for entity=1:numel(r.Entities{dim+1})
                q=mdemat.common.fem.elementDof(dim,entity,1,"scalarMoment",d);
                q.TestExponents=zeros(1,dim); q.TestCoefficients=1; q.Variant="reference";
                dofs(end+1,1)=q; %#ok<AGROW>
            end
        end
    end
    r.Dofs=dofs; r.NDofs=numel(dofs);
elseif r.Conformity=="L2"&&r.ValueShape==1&&ismember(r.Degree,[0,1])
    if topology.Type=="simplex", kind="P"; else, kind="Q"; end
    E=mdemat.common.fem.polynomialExponents(d,r.Degree,kind);
    dofs=repmat(mdemat.common.fem.elementDof(d,1,1,"scalarMoment",d),size(E,1),1);
    for slot=1:size(E,1)
        q=mdemat.common.fem.elementDof(d,1,slot,"scalarMoment",d);
        q.TestExponents=E(slot,:); q.TestCoefficients=1; q.Variant="reference";
        dofs(slot)=q;
    end
    r.Dofs=dofs; r.NDofs=numel(dofs);
else
    error('mdemat:fem:CochainSpace','Supported scalar endpoints are H1 Lagrange degree 1/2 and L2 degree 0/1.');
end
if r.NDofs~=space.NLocalDofs
    error('mdemat:fem:CochainSpace','The cochain moments do not match this scalar polynomial space.');
end
ids=mdemat.common.fem.internal.selection(space,options.elements);
c=[]; seen=false(space.NGlobalDofs,1);
for cell=ids
    geometry=space.cellGeometry(cell);
    jet=struct('Value',@(xi)basisValues(space.Element,geometry,xi,0), ...
        'Gradient',@(xi)basisValues(space.Element,geometry,xi,1), ...
        'Hessian',@(xi)basisValues(space.Element,geometry,xi,2),'ReferenceCoordinates',true);
    D=mdemat.common.fem.applyElementDofs(r,geometry,jet);
    b=mdemat.common.fem.applyElementDofs(r,geometry,field);
    if rcond(D)<100*eps
        error('mdemat:fem:CochainRank','Canonical scalar moments are not unisolvent.');
    end
    local=D\b;
    if isempty(c), c=zeros(space.NGlobalDofs,size(local,2),'like',local); end
    if size(local,2)~=size(c,2)
        error('mdemat:fem:CochainField','The number of field columns changed between cells.');
    end
    ix=space.dofIndices(cell); shared=seen(ix);
    if any(shared)&&norm(c(ix(shared),:)-local(shared,:),'fro')>options.tolerance*max(1,norm(local,'fro'))
        error('mdemat:fem:IncompatibleTrace','Cochain coefficients disagree on a shared mesh entity.');
    end
    c(ix,:)=local; seen(ix)=true;
end
if isempty(c), c=zeros(space.NGlobalDofs,1); end
end

function values=basisValues(element,geometry,xi,order)
% Cochain functionals act on the actual specialized physical basis.
t=element.tabulateCell(geometry,xi,order);nl=element.NDofs;nv=element.ValueShape;d=element.NDims;nq=size(xi,2);
if order==0
    values=reshape(permute(t.Values,[2,3,1]),nv,nq,1,nl);
elseif order==1
    values=reshape(permute(t.Gradients,[2,3,4,1]),nv,d,nq,1,nl);
else
    values=reshape(permute(reshape(t.Hessians,nl,1,d,d,nq),[2,3,4,5,1]),nv,d,d,nq,1,nl);
end
end
