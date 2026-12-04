function [xi,X,A,jacobian] = entityEmbedding(entity,eta)
%ENTITYEMBEDDING Affine canonical entity coordinates in reference/physical cells.
% Edges use [-.5,.5]; triangles {0,e_i}; quadrilaterals [-.5,.5]^2.
k=entity.Dimension; physical=entity.Vertices; reference=entity.ReferenceVertices;
if size(eta,1)~=k, error('mdemat:fem:EntityCoordinates','Wrong entity coordinate dimension.'); end
if k==0
    xi=repmat(reference(:,1),1,size(eta,2));
    [b,A]=explicitEmbedding(entity,physical(:,1),zeros(size(physical,1),0),k);
    X=repmat(b,1,size(eta,2));jacobian=1;return
end
[b,A]=embedding(physical,k,string(entity.Type));
[b,A]=explicitEmbedding(entity,b,A,k);
[br,Ar]=embedding(reference,k,string(entity.Type));
X=b+A*eta; xi=br+Ar*eta;
jacobian=sqrt(det(A.'*A));
if ~(isfinite(jacobian) && jacobian>0)
    error('mdemat:fem:DegenerateEntity','Canonical entity has zero measure.');
end
end

function [b,A]=explicitEmbedding(entity,b,A,k)
if isfield(entity,'PhysicalEmbeddingOrigin')&&isfield(entity,'PhysicalEmbeddingJacobian')
    % Structured cells can provide exact affine widths independently of
    % subtraction between rounded, translated absolute vertex values.
    b=entity.PhysicalEmbeddingOrigin;A=entity.PhysicalEmbeddingJacobian;
    d=size(entity.Vertices,1);
    if ~isnumeric(b)||~isnumeric(A)||~isreal(b)||~isreal(A)|| ...
            ~isequal(size(b),[d,1])||~isequal(size(A),[d,k])|| ...
            any(~isfinite(b(:)))||any(~isfinite(A(:)))
        error('mdemat:fem:EntityEmbedding','Invalid explicit physical entity embedding.');
    end
end
end

function [b,A]=embedding(v,k,type)
if k==1
    b=(v(:,1)+v(:,2))/2; A=v(:,2)-v(:,1);
elseif lower(type)=="simplex"
    b=v(:,1); A=v(:,2:k+1)-b;
elseif k==2
    % Four vertices are a cyclic canonical face, never a diagonal pair.
    A=[v(:,2)-v(:,1),v(:,4)-v(:,1)]; b=v(:,1)+sum(A,2)/2;
elseif k==3
    A=[v(:,2)-v(:,1),v(:,3)-v(:,1),v(:,5)-v(:,1)]; b=v(:,1)+sum(A,2)/2;
else
    error('mdemat:fem:EntityType','Unsupported canonical entity.');
end
end
