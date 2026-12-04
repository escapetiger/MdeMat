function values = applyElementDofs(recipe,geometry,jet,options)
%APPLYELEMENTDOFS Apply canonical physical duals to a smooth field/explicit jet.
% Returns NDofs x nFields. Value callback input is d x nq x 1 and output
% nv x nq x 1 x nFields. Gradient/Hessian add Cartesian derivative axes
% after nv. Missing derivatives are errors; no numerical differences are used.
arguments
    recipe struct
    geometry struct
    jet
    options.quadratureDegree (1,1) double = NaN
    options.dofs = 1:numel(recipe.Dofs)
end
d=size(recipe.ReferenceVertices,1); nv=recipe.ValueShape; values=[];
selected=reshape(options.dofs,1,[]);
if ~isnumeric(selected) || any(~isfinite(selected)) || any(selected~=fix(selected)) || ...
        any(selected<1 | selected>numel(recipe.Dofs))
    error('mdemat:fem:DofSelection','Local dual IDs must be valid finite integers.');
end
degree=2*recipe.EmbeddedSuperdegree+4;
if isfinite(options.quadratureDegree), degree=options.quadratureDegree; end
for a=1:numel(selected)
    dof=recipe.Dofs(selected(a)); k=dof.EntityDimension;
    entity=geometry.Entities{k+1}{dof.EntityIndex}; kind=string(dof.Kind);
    if any(kind==["value","derivative","normalDerivativePoint"])
        eta=dof.EntityCoordinates;
        if isempty(eta), eta=zeros(k,1); end
        [xi,X]=mdemat.common.fem.entityEmbedding(entity,reshape(eta,k,1));
        if kind=="value"
            v=sample(jet,"Value",X,nv,d,xi); row=reshape(v(1,1,:),1,[]);
        elseif kind=="normalDerivativePoint"
            v=sample(jet,"Gradient",X,nv,d,xi); row=normalDerivative(v,entity.Normal,d,1);
        else
            orders=dof.DerivativeOrders; total=sum(orders);
            if total==1
                v=sample(jet,"Gradient",X,nv,d,xi); axis=find(orders); row=reshape(v(1,axis,1,:),1,[]);
            elseif total==2
                v=sample(jet,"Hessian",X,nv,d,xi); axes=find(orders);
                if numel(axes)==1, axes=[axes,axes]; end
                row=reshape(v(1,axes(1),axes(2),1,:),1,[]);
            else
                error('mdemat:fem:DerivativeOrder','Only first and second Cartesian jet duals are supported.');
            end
        end
    elseif kind=="vectorMoment" || (kind=="scalarMoment" && k==d && string(dof.Variant)=="reference")
        % Interior tests are specified in the original cell coordinates;
        % canonical vertex reordering must not permute inverse-Piola data.
        [eta,w]=mdemat.common.fem.referenceRule(recipe.CellType,degree);
        X=geometry.Origin+geometry.Jacobian*eta; xi=eta;
        v=sample(jet,"Value",X,nv,d,xi);
        tests=testValues(dof,eta);
        if kind=="vectorMoment"
            switch string(recipe.MappingKind)
                case "contravariantPiola", inverse=det(geometry.Jacobian)*(geometry.Jacobian\eye(d));
                case "covariantPiola", inverse=geometry.Jacobian.';
                otherwise, inverse=eye(d);
            end
            v=reshape(inverse*reshape(v,nv,[]),nv,size(X,2),[]);
        end
        row=integrate(v,tests,w);
    else
        [xi,w,X,eta,jac]=mdemat.common.fem.entityRule(entity,degree);
        nq=size(X,2);
        switch kind
            case "valueMean"
                v=sample(jet,"Value",X,nv,d,xi); row=integrate(v,ones(1,nq),w/sum(w));
            case "normalDerivativeMean"
                v=sample(jet,"Gradient",X,nv,d,xi);
                normal=normalDerivative(v,entity.Normal,d,nq);
                row=(w/sum(w))*normal;
            case "scalarMoment"
                v=sample(jet,"Value",X,nv,d,xi); tests=testValues(dof,eta);
                if string(dof.Variant)~="reference", w=w*jac; end
                row=integrate(v,tests,w);
            case "normalMoment"
                v=sample(jet,"Value",X,nv,d,xi);
                projected=reshape(entity.Normal,1,d)*reshape(v,d,[]);
                projected=reshape(projected,1,nq,[]);
                row=integrate(projected,testValues(dof,eta),w*jac);
            case "tangentMoment"
                v=sample(jet,"Value",X,nv,d,xi); tests=testValues(dof,eta);
                if string(dof.Variant)=="entityContravariant"
                    [~,~,A]=mdemat.common.fem.entityEmbedding(entity,eta(:,1));
                    physicalTests=A*tests/jac;
                else
                    physicalTests=entity.TangentFrame*tests;
                end
                row=integrate(v,physicalTests,w*jac);
            otherwise
                error('mdemat:fem:DofKind','Unsupported dual functional %s.',kind);
        end
    end
    if isempty(values)
        values=zeros(numel(selected),numel(row),'like',row);
    elseif size(values,2)~=numel(row)
        error('mdemat:fem:FieldShape','Jet callbacks disagree on the number of fields.');
    end
    values(a,:)=row;
end
if isempty(values), values=zeros(0,0); end
end

function T=testValues(dof,eta)
E=dof.TestExponents; C=dof.TestCoefficients;
if isempty(C), T=ones(1,size(eta,2)); return; end
M=ones(size(E,1),size(eta,2));
for j=1:size(eta,1), M=M.*eta(j,:).^E(:,j); end
T=C.'*M;
end

function row=integrate(v,tests,w)
nq=numel(w); nv=size(v,1); nf=numel(v)/(nv*nq);
if size(tests,1)~=nv || size(tests,2)~=nq
    error('mdemat:fem:MomentShape','Moment polynomial components do not match the sampled field.');
end
row=zeros(1,nf,'like',v);
for j=1:nv
    row=row+(w.*conj(tests(j,:)))*reshape(v(j,:,:),nq,nf);
end
end

function row=normalDerivative(v,normal,d,nq)
nf=numel(v)/(d*nq); row=zeros(nq,nf,'like',v);
for j=1:d, row=row+normal(j)*reshape(v(1,j,:,:),nq,nf); end
end

function value=sample(jet,component,X,nv,d,xi)
if isa(jet,'function_handle')
    if component~="Value", error('mdemat:fem:MissingJet','An explicit %s callback is required.',component); end
    callback=jet;
elseif isstruct(jet) && isfield(jet,component)
    callback=jet.(component);
elseif isnumeric(jet) && component=="Value"
    callback=jet;
else
    error('mdemat:fem:MissingJet','An explicit %s callback is required.',component);
end
if isstruct(jet) && isfield(jet,'ReferenceCoordinates') && jet.ReferenceCoordinates
    argument=xi;
else
    argument=X;
end
if isa(callback,'function_handle'), value=callback(reshape(argument,d,size(X,2),1)); else, value=callback; end
if ~isnumeric(value) || any(~isfinite(value(:)))
    error('mdemat:fem:FieldShape','Jet callbacks must return finite numeric arrays.');
end
nq=size(X,2);
if component=="Value"
    if size(value,1)~=nv, error('mdemat:fem:FieldShape','Value callback has the wrong component count.'); end
    if ~isa(callback,'function_handle')
        value=repmat(reshape(value,nv,1,[]),1,nq,1);
    elseif size(value,2)~=nq
        % A constant callback may return an explicit nv-by-nFields matrix.
        if size(value,2)==1, value=repmat(reshape(value,nv,1,[]),1,nq,1);
        else, error('mdemat:fem:FieldShape','Value callback has the wrong point axis.'); end
    end
    value=reshape(value,nv,nq,[]);
elseif component=="Gradient"
    if nv==1 && size(value,1)==d && size(value,2)==nq && (size(value,1)~=1 || size(value,2)~=d)
        value=reshape(value,1,d,nq,[]);
    end
    if size(value,1)~=nv || size(value,2)~=d || size(value,3)~=nq
        error('mdemat:fem:FieldShape','Gradient callback must have axes nv x d x nq x 1 x nFields.');
    end
    value=reshape(value,nv,d,nq,[]);
else
    if nv==1 && size(value,1)==d && size(value,2)==d && size(value,3)==nq && d>1
        value=reshape(value,1,d,d,nq,[]);
    end
    if size(value,1)~=nv || size(value,2)~=d || size(value,3)~=d || size(value,4)~=nq
        error('mdemat:fem:FieldShape','Hessian callback must have axes nv x d x d x nq x 1 x nFields.');
    end
    value=reshape(value,nv,d,d,nq,[]);
end
end
