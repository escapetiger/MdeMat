function F=recipeTrace(func,X,localFace,mode,args)
% Boundary callbacks retain the existing explicit flat physical-point API.
if ismember(string(mode),["face","face_full"]),values=func(X,localFace,args{:});else,values=func(X,args{:});end
if ~isnumeric(values)||any(~isfinite(values(:))),error('mdemat:dg:BoundaryShape','DG boundary callbacks require finite numeric samples.');end
values=full(values);nq=size(X,2);
if isscalar(values),F=repmat(values,nq,1);
elseif size(values,2)==nq,F=reshape(values,[],nq).';
elseif size(values,1)==nq,F=reshape(values,nq,[]);
else,error('mdemat:dg:BoundaryShape','Boundary values must have one scalar sample per point and field.');end
end
