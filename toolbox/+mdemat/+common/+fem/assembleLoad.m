function b=assembleLoad(space,source,options)
%ASSEMBLELOAD Integrate conjugated scalar/vector basis against nv-component source.
arguments
    space
    source
    options.elements (1,:) double = 1:space.NMeshElements
    options.quadratureDegree = []
end
ids=mdemat.common.fem.internal.selection(space,options.elements);p=options.quadratureDegree;
if isempty(p),p=2*space.Element.EmbeddedSuperdegree+2;end
[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,p);nq=numel(w);nv=space.Element.ValueShape;
b=[];
for k=1:numel(ids)
    e=ids(k);g=space.cellGeometry(e);X=reshape(g.Origin+g.Jacobian*xi,space.NDims,nq,1);
    F=mdemat.common.fem.internal.sourceValues(source,X,nv);nf=size(F,4);
    if isempty(b),b=zeros(space.NGlobalDofs,nf,'like',F);elseif size(b,2)~=nf,error('mdemat:fem:SourceShape','Field count changed between cells.');end
    T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=0);
    z=zeros(space.NLocalDofs,nf,'like',F);
    for q=1:nq,z=z+conj(T.Values(:,:,q))*reshape(F(:,q,1,:),nv,nf)*(abs(g.Determinant)*w(q));end
    ix=space.dofIndices(e);b(ix,:)=b(ix,:)+z;
end
if isempty(ids)
    nf=1;if isnumeric(source),if size(source,1)~=nv,error('mdemat:fem:SourceShape','A constant source has nv rows.');end;nf=size(source,2);end
    b=zeros(space.NGlobalDofs,nf);
end
end
