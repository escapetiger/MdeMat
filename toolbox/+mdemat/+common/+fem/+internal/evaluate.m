function Y=evaluate(kind,space,c,xi,opt)
ids=mdemat.common.fem.internal.selection(space,opt.elements);
if ~isnumeric(c)||size(c,1)~=space.NGlobalDofs||any(~isfinite(c(:))),error('mdemat:fem:CoefficientShape','Expected ng-by-nFields coefficients.');end
nq=size(xi,2);ne=numel(ids);nf=size(c,2);nv=space.Element.ValueShape;d=space.NDims;
if size(xi,1)~=d||ndims(xi)>3||~ismember(size(xi,3),[1,ne]),error('mdemat:fem:EvaluationPoints','Points require d-by-nq or d-by-nq-by-ne coordinates.');end
if ismember(kind,["divergence","curl"])&&(nv~=d||d<2),error('mdemat:fem:ValueShape','Divergence/curl require an intrinsic vector space in dimension two or three.');end
switch kind
    case "value",field='Values';axes=nv;order=0;
    case "gradient",field='Gradients';axes=[nv,d];order=1;
    case "hessian",field='Hessians';axes=[d,d];order=2;if nv~=1,error('mdemat:fem:ValueShape','Hessian evaluation requires a scalar space.');end
    case "divergence",field='Divergence';axes=1;order=1;
    case "curl",field='Curl';axes=1;if d==3,axes=3;end;order=1;
end
% Samples have intrinsic/point/cell/field axes and are necessarily dense.
% Keep sparse global coefficients sparse; only use a full empty prototype.
Y=zeros([axes,nq,ne,nf],'like',full(c([])));nc=prod(axes);
for k=1:ne
    page=1;if size(xi,3)>1,page=k;end;xik=xi(:,:,page);
    if opt.coordinateSystem=="physical"
        geom=space.cellGeometry(ids(k));physicalPoints=xik;
        xik=geom.Jacobian\(physicalPoints-geom.Origin);
        out=mdemat.common.fem.internal.referenceOutside(space,xik,geom,physicalPoints);
    else
        out=mdemat.common.fem.internal.referenceOutside(space,xik);
    end
    if any(out)&&opt.outside=="error",error('mdemat:fem:OutsideCell','An evaluation point lies outside its selected cell.');end
    T=mdemat.common.fem.cellTabulation(space,xik,elements=ids(k),derivativeOrder=order);
    V=reshape(T.(field),space.NLocalDofs,nc*nq);
    z=full(V.'*c(space.dofIndices(ids(k)),:));
    if any(out),z=reshape(z,nc,nq,nf);z(:,out,:)=NaN;z=reshape(z,nc*nq,nf);end
    if numel(axes)==1,Y(:,:,k,:)=reshape(z,[axes,nq,1,nf]);else,Y(:,:,:,k,:)=reshape(z,[axes,nq,1,nf]);end
end
if opt.valueLayout=="scalar"
    if nv~=1||~ismember(kind,["value","gradient"]),error('mdemat:fem:ValueLayout','Scalar layout only supports scalar values and gradients.');end
    if kind=="value",Y=reshape(Y,nq,ne,nf);else,Y=permute(reshape(Y,d,nq,ne,nf),[2,3,1,4]);end
end
end
