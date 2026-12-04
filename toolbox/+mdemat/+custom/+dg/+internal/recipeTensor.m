function A=recipeTensor(field,X,d,nCells,cellId,args)
% Explicit DG flat-point callback adaptation at the method boundary.
nq=size(X,2);
if isa(field,'function_handle')
    value=field(reshape(X,d,nq),args{:});
    if ~isnumeric(value)||any(~isfinite(value(:))),error('mdemat:fem:InvalidTensorField','DG tensor samples must be finite numeric data.');end
    value=full(value);
    if isscalar(value),A=repmat(value*eye(d),1,1,nq);
    elseif isequal(size(value),[d,d]),A=repmat(value,1,1,nq);
    elseif isequal(size(value),[1,nq]),A=eye(d).*reshape(value,1,1,nq);
    elseif isequal(size(value),[d*d,nq]),A=reshape(value,d,d,nq);
    elseif size(value,1)==d&&size(value,2)==d&&size(value,3)==nq,A=reshape(value,d,d,nq);
    else,error('mdemat:fem:InvalidTensorField','DG tensor callbacks return scalar or d^2-by-nPoints samples.');end
else
    A=mdemat.custom.dg.cellCoefficientPages(field,[d,d],nCells,cellId);A=repmat(reshape(A,d,d),1,1,nq);
end
end
