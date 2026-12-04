function C=coefficientValues(coefficient,X,n,cellId,tensorShape)
% Tensor axes precede quadrature and cell axes. Cell records use actual IDs.
if nargin<5,tensorShape=[n,n];end
nq=size(X,2);wasCallback=isa(coefficient,'function_handle');
if wasCallback
    C=coefficient(X);
elseif isstruct(coefficient)
    if ~all(isfield(coefficient,{'Layout','ElementIds','Values'}))||string(coefficient.Layout)~="cell"
        error('mdemat:fem:Coefficient','Expected a Layout="cell" coefficient record.');
    end
    ids=coefficient.ElementIds;
    if ~isnumeric(ids)||any(~isfinite(ids))||any(ids~=fix(ids))||any(ids<1)||numel(unique(ids))~=numel(ids)
        error('mdemat:fem:Coefficient','ElementIds must be unique valid cell IDs.');
    end
    ix=find(ids==cellId);if isempty(ix),error('mdemat:fem:Coefficient','Coefficient record misses a selected cell.');end
    raw=coefficient.Values;
    if size(raw,1)==1&&size(raw,2)==1&&numel(raw)==numel(ids)
        C=raw(ix);
    else
        nr=numel(tensorShape);sz=size(raw);sz(end+1:nr+1)=1;
        if ~isequal(sz(1:nr),tensorShape)||sz(nr+1)~=numel(ids)||prod(sz(nr+2:end))~=1
            error('mdemat:fem:CoefficientShape','Cell coefficient tensor dimensions differ.');
        end
        raw=reshape(raw,n*n,[]);C=reshape(raw(:,ix),tensorShape);
    end
else
    C=coefficient;
end
if ~isnumeric(C)||any(~isfinite(C(:))),error('mdemat:fem:Coefficient','Coefficient must be finite numeric data.');end
C=full(C);
if isscalar(C)
    C=repmat(C*eye(n),1,1,nq);return
end
if numel(C)==n*n&&isequal(size(C),tensorShape)
    C=repmat(reshape(C,n,n),1,1,nq);return
end
if wasCallback&&size(C,1)==1&&size(C,2)==nq&&size(C,3)==1
    z=reshape(C,1,1,nq);C=eye(n).*z;return
end
sz=size(C);nr=numel(tensorShape);sz(end+1:nr+2)=1;
if ~isequal(sz(1:nr),tensorShape)||sz(nr+1)~=nq||sz(nr+2)~=1||prod(sz(nr+3:end))~=1
    error('mdemat:fem:CoefficientShape','Sampled coefficient tensor axes must precede nq and ne.');
end
C=reshape(C,n,n,nq);
end
