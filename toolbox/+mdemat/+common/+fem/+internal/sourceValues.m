function F=sourceValues(source,X,nv)
% Source constants have nv-by-nFields, sampled callbacks nv-by-nq-by-ne-by-nFields.
nq=size(X,2);ne=size(X,3);sampled=isa(source,'function_handle');
if sampled,F=source(X);else,F=source;end
if ~isnumeric(F)||any(~isfinite(F(:)))
    error('mdemat:fem:Source','Source must return finite numeric values.');
end
F=full(F);
if ~sampled || ismatrix(F)&&size(F,1)==nv&&size(F,2)~=nq
    if size(F,1)~=nv||ndims(F)>2,error('mdemat:fem:SourceShape','A constant source has nv-by-nFields entries.');end
    F=repmat(reshape(F,nv,1,1,[]),1,nq,ne,1);
else
    if size(F,1)~=nv||size(F,2)~=nq||size(F,3)~=ne||ndims(F)>4
        error('mdemat:fem:SourceShape','Sampled source has nv-by-nq-by-ne-by-nFields entries.');
    end
end
end
