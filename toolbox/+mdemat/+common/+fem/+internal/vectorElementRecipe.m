function recipe = vectorElementRecipe(cellType,family,degree)
%VECTORELEMENTRECIPE Polynomial spaces and exact entity moment recipes.
%   Coefficients contain candidate polynomials, not a preoriented nodal
%   basis. cellTabulation applies signed Piola and the physical dual once.
if ~(isnumeric(degree)&&isscalar(degree)&&isreal(degree)&&isfinite(degree)&&degree==fix(degree))
    error('mdemat:fem:InvalidDegree','The element degree must be a finite integer.');
end
isFirst=any(family==["RaviartThomas","NedelecFirst"]);
if (isFirst&&~ismember(degree,[0,1]))||(~isFirst&&~ismember(degree,[1,2]))
    error('mdemat:fem:UnsupportedDegree','RT/N1 support k=0,1; BDM/N2 support p=1,2.');
end
topology=mdemat.data.mesh.referenceCell(cellType);
d=size(topology.Vertices,1);
if ~ismember(d,[2,3])
    error('mdemat:fem:UnsupportedCell','Vector elements require a two- or three-dimensional cell.');
end
tensor=size(topology.Vertices,2)==2^d;
if tensor&&~isFirst
    error('mdemat:fem:UnsupportedCell','BDM and second-kind Nedelec elements support simplex cells.');
end
if tensor
    if d==2, cellType="quadrilateral"; else, cellType="hexahedron"; end
else
    if d==2, cellType="triangle"; else, cellType="tetrahedron"; end
end
hdiv=any(family==["RaviartThomas","BrezziDouglasMarini"]);
if hdiv, conformity="Hdiv"; mapping="contravariantPiola";
else, conformity="Hcurl"; mapping="covariantPiola"; end
recipe=mdemat.common.fem.elementRecipe(cellType,family,degree,conformity,d);
recipe.MappingKind=mapping;
recipe.DualVariant="orthonormalIntegralMoments";
if isFirst
    recipe.DegreeConvention="lowestOrderZero";
    recipe.EmbeddedSubdegree=degree;
    recipe.EmbeddedSuperdegree=degree+1;
else
    recipe.DegreeConvention="polynomialDegree";
    recipe.EmbeddedSubdegree=degree;
    recipe.EmbeddedSuperdegree=degree;
end
[E,C]=candidateSpace(family,d,degree,tensor);
recipe.Exponents=E; recipe.Coefficients=C;
empty=mdemat.common.fem.elementDof(d,1,1,"vectorMoment",d);
dofs=repmat(empty,0,1);
if hdiv
    [TE,TC]=scalarTests(d-1,degree,tensor);
    for entity=1:numel(topology.Entities{d})
        dofs=appendMoments(dofs,d-1,entity,"normalMoment",TE,TC,d,"");
    end
    if tensor
        [TE,TC]=componentTensorTests(d,degree,"div");
    elseif family=="RaviartThomas"
        [TE,TC]=fullVectorTests(d,degree-1,false);
        TC=orthonormalize(TE,TC,false);
    else
        [TE,TC]=compatibleTests("NedelecFirst",d,degree-2);
    end
    dofs=appendMoments(dofs,d,1,"vectorMoment",TE,TC,d,"inversePiola");
else
    [TE,TC]=scalarTests(1,degree,false);
    for entity=1:numel(topology.Entities{2})
        dofs=appendMoments(dofs,1,entity,"tangentMoment",TE,TC,d,"");
    end
    if d==3
        if tensor
            [TE,TC]=componentTensorTests(2,degree,"curl");
        elseif family=="NedelecFirst"
            [TE,TC]=fullVectorTests(2,degree-1,false);
            TC=orthonormalize(TE,TC,false);
        else
            [TE,TC]=compatibleTests("RaviartThomas",2,degree-2);
        end
        for entity=1:numel(topology.Entities{3})
            dofs=appendMoments(dofs,2,entity,"tangentMoment",TE,TC,d,"entityContravariant");
        end
    end
    if tensor
        [TE,TC]=componentTensorTests(d,degree,"curl");
    elseif family=="NedelecFirst"
        [TE,TC]=fullVectorTests(d,degree-d+1,false);
        TC=orthonormalize(TE,TC,false);
    else
        [TE,TC]=compatibleTests("RaviartThomas",d,degree-d);
    end
    dofs=appendMoments(dofs,d,1,"vectorMoment",TE,TC,d,"inversePiola");
end
recipe.Dofs=dofs;
recipe.NDofs=numel(dofs);
if recipe.NDofs~=size(C,3)
    error('mdemat:fem:InvalidRecipe','Polynomial dimension and canonical dual count disagree.');
end
end

function dofs=appendMoments(dofs,dim,entity,kind,E,C,d,variant)
for slot=1:size(C,3)
    q=mdemat.common.fem.elementDof(dim,entity,slot,kind,d);
    q.TestExponents=E; q.TestCoefficients=C(:,:,slot); q.Variant=variant;
    dofs(end+1,1)=q; %#ok<AGROW>
end
end

function [E,C]=candidateSpace(family,d,p,tensor)
if tensor
    E=exponents(d,p+1,true); C=zeros(size(E,1),d,0);
    for component=1:d
        if family=="RaviartThomas", bounds=p*ones(1,d); bounds(component)=p+1;
        else, bounds=(p+1)*ones(1,d); bounds(component)=p; end
        active=find(all(E<=bounds,2));
        for row=active.'
            q=zeros(size(E,1),d); q(row,component)=1; C(:,:,end+1)=q; %#ok<AGROW>
        end
    end
    return
end
if any(family==["BrezziDouglasMarini","NedelecSecond"])
    [E,C]=fullVectorTests(d,p,false); return
end
E=exponents(d,p+1,false); C=zeros(size(E,1),d,0);
active=find(sum(E,2)<=p);
for component=1:d
    for row=active.'
        q=zeros(size(E,1),d); q(row,component)=1; C(:,:,end+1)=q; %#ok<AGROW>
    end
end
if family=="RaviartThomas"
    H=exponents(d,p,false); H=H(sum(H,2)==p,:);
    for monomial=1:size(H,1)
        q=zeros(size(E,1),d);
        for component=1:d
            alpha=H(monomial,:); alpha(component)=alpha(component)+1;
            q(all(E==alpha,2),component)=1;
        end
        C(:,:,end+1)=q; %#ok<AGROW>
    end
elseif d==2
    H=exponents(d,p,false); H=H(sum(H,2)==p,:);
    for monomial=1:size(H,1)
        q=zeros(size(E,1),d);
        alpha=H(monomial,:); alpha(2)=alpha(2)+1; q(all(E==alpha,2),1)=-1;
        alpha=H(monomial,:); alpha(1)=alpha(1)+1; q(all(E==alpha,2),2)=1;
        C(:,:,end+1)=q; %#ok<AGROW>
    end
else
    % Each coefficient of x.q supplies a disjoint sum constraint. Its
    % nullspace has an exact sparse difference basis, without rank picking.
    H=exponents(d,p+2,false); H=H(sum(H,2)==p+2,:);
    for monomial=1:size(H,1)
        components=find(H(monomial,:)>0);
        for j=2:numel(components)
            q=zeros(size(E,1),d);
            a=components(1); alpha=H(monomial,:); alpha(a)=alpha(a)-1;
            q(all(E==alpha,2),a)=-1;
            a=components(j); alpha=H(monomial,:); alpha(a)=alpha(a)-1;
            q(all(E==alpha,2),a)=1;
            C(:,:,end+1)=q; %#ok<AGROW>
        end
    end
end
end

function [E,C]=compatibleTests(family,d,p)
if p<0, E=zeros(0,d); C=zeros(0,d,0); return; end
[E,C]=candidateSpace(family,d,p,false);
C=orthonormalize(E,C,false);
end

function [E,C]=fullVectorTests(d,p,tensor)
if p<0, E=zeros(0,d); C=zeros(0,d,0); return; end
E=exponents(d,p,tensor); C=zeros(size(E,1),d,d*size(E,1));
j=0;
for component=1:d
    for row=1:size(E,1)
        j=j+1; C(row,component,j)=1;
    end
end
% Candidate spaces retain monomials. Moment callers orthonormalize below.
end

function [E,C]=scalarTests(d,p,tensor)
E=exponents(d,p,tensor); C=reshape(eye(size(E,1)),size(E,1),1,size(E,1));
% Canonical edges use the centered interval even on simplex cells.
C=orthonormalize(E,C,tensor||d==1);
end

function [E,C]=componentTensorTests(d,p,kind)
if p==0, E=zeros(0,d); C=zeros(0,d,0); return; end
E=exponents(d,p,true); C=zeros(size(E,1),d,0);
for component=1:d
    if kind=="div", bounds=p*ones(1,d); bounds(component)=p-1;
    else, bounds=(p-1)*ones(1,d); bounds(component)=p; end
    for row=find(all(E<=bounds,2)).'
        q=zeros(size(E,1),d); q(row,component)=1; C(:,:,end+1)=q; %#ok<AGROW>
    end
end
C=orthonormalize(E,C,true);
end

function C=orthonormalize(E,C,tensor)
M=zeros(size(E,1));
for i=1:size(E,1)
    for j=1:size(E,1)
        alpha=E(i,:)+E(j,:);
        if tensor
            if any(mod(alpha,2)), value=0;
            else, value=prod(1./((alpha+1).*2.^alpha)); end
        else
            value=prod(factorial(alpha))/factorial(sum(alpha)+size(E,2));
        end
        M(i,j)=value;
    end
end
for j=1:size(C,3)
    for i=1:j-1
        a=sum(sum(C(:,:,i).*(M*C(:,:,j))));
        C(:,:,j)=C(:,:,j)-a*C(:,:,i);
    end
    scale=sqrt(sum(sum(C(:,:,j).*(M*C(:,:,j)))));
    C(:,:,j)=C(:,:,j)/scale;
end
end

function E=exponents(d,p,tensor)
axes=cell(1,d); [axes{:}]=ndgrid(0:p);
E=zeros(numel(axes{1}),d);
for j=1:d, E(:,j)=axes{j}(:); end
if ~tensor, E=E(sum(E,2)<=p,:); end
[~,order]=sortrows([sum(E,2),E],1:d+1); E=E(order,:);
end
