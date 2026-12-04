function G=recipeUpwind(space,bcType,field,bias,options)
%RECIPEUPWIND Conservative upwind DG with physical mass-normalized residual.
% The supplied bias selects the trace; field supplies its own cell's a.n.
arguments
    space
    bcType
    field
    bias = []
    options.func = []
    options.mode = ''
    options.args cell = {}
    options.maxBytes (1,1) double {mustBePositive} = 128*1024^2
end
if space.Conformity~="L2"||space.Element.ValueShape~=1||isempty(space.Element.Recipe)
    error('mdemat:dg:RecipeSpace','Upwind requires a scalar recipe-defined L2 space.');
end
d=space.NDims;nl=space.NLocalDofs;ng=space.NGlobalDofs;ne=space.NMeshElements;
field=mdemat.custom.dg.cellCoefficientPages(field,d,ne);
if isempty(bias),bias=field;else,bias=mdemat.custom.dg.cellCoefficientPages(bias,d,ne);end
isLoad=~isempty(options.func);partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,bcType);
p=2*space.Element.EmbeddedSuperdegree+4;[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,p);nq=numel(w);
localBytes=64*(d+1)*nl^2+32*nl*d*nq;
if options.maxBytes<localBytes+64,error('mdemat:fem:MemoryBudget','An upwind DG cell exceeds maxBytes.');end
if isLoad
    G=zeros(ng,1);if string(bcType)=="periodic",return;end
else
    buffer=mdemat.common.fem.internal.cooBuffer(ng,ng,options.maxBytes-localBytes,ne*nl^2*(1+numel(space.Element.Recipe.Entities{d})));
end
for e=1:ne
    geom=space.cellGeometry(e);T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);
    V=reshape(T.Values,nl,nq);W=w*abs(geom.Determinant);M=(conj(V).*W)*V.';ids=space.dofIndices(e);
    a=mdemat.custom.dg.cellCoefficientPages(field,d,ne,e);b=mdemat.custom.dg.cellCoefficientPages(bias,d,ne,e);
    if ~isLoad
        raw=zeros(nl,nl,'like',a);
        for j=1:d,raw=raw-a(j)*(conj(reshape(T.Gradients(:,1,j,:),nl,nq)).*W)*V.';end
        buffer=mdemat.common.fem.internal.cooAppend(buffer,ids,ids,M\raw);
    end
    for lf=1:numel(geom.Entities{d})
        face=mdemat.custom.dg.internal.recipeFace(space,geom,lf,p,partners);inflow=real(b(:).'*face.Normal)<0;
        if ~isreal(b),error('mdemat:dg:UpwindBias','Upwind bias must be real.');end
        coefficient=a(:).'*face.Normal;
        if isLoad
            if face.Neighbor>0||~inflow,continue;end
            values=mdemat.custom.dg.internal.recipeTrace(options.func,face.Coordinates,face.LocalFace,options.mode,options.args);
            raw=(conj(face.Values).*(face.Weights*coefficient))*values;load=M\raw;
            if size(G,2)~=size(load,2)
                if any(G(:)),error('mdemat:dg:BoundaryShape','Boundary field count changed between facets.');end
                G=zeros(ng,size(load,2),'like',load);
            end
            G(ids,:)=G(ids,:)+load;
        else
            if inflow
                if face.Neighbor==0,continue;end
                columns=space.dofIndices(face.Neighbor);U=face.OtherValues;
            else,columns=ids;U=face.Values;end
            raw=(conj(face.Values).*(face.Weights*coefficient))*U.';
            buffer=mdemat.common.fem.internal.cooAppend(buffer,ids,columns,M\raw);
        end
    end
end
if ~isLoad,G=mdemat.common.fem.internal.cooFinish(buffer);end
end
