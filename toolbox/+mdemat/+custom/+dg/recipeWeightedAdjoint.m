function G=recipeWeightedAdjoint(space,bcType,penaltyType,c,weight,derivative,direction,options)
%RECIPEWEIGHTEDADJOINT One-dimensional gauge pair in the ordinary L2 product.
% A=c*a*d(u/a)/dx, A*=-c*d(a*u)/dx/a. Physical dWeight is explicit.
% Boundary and jump terms follow the same gauge normalization and signs.
arguments
    space
    bcType
    penaltyType
    c
    weight
    derivative
    direction
    options.func = []
    options.args cell = {}
    options.penalty = []
    options.maxBytes (1,1) double {mustBePositive} = 128*1024^2
end
if space.NDims~=1,error('mdemat:fem:WeightedOperatorDimension','The weighted pair is one-dimensional.');end
if space.Conformity~="L2"||space.Element.ValueShape~=1,error('mdemat:dg:RecipeSpace','Weighted DG requires a scalar L2 space.');end
nl=space.NLocalDofs;ng=space.NGlobalDofs;isLoad=~isempty(options.func);
partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,bcType);p=2*space.Element.EmbeddedSuperdegree+8;
[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,p);nq=numel(w);buffers=cell(3,1);
G=repmat({{sparse(ng,ng)}},2,2);
if isLoad
    G=repmat({{zeros(ng,1)}},2,2);if string(bcType)=="periodic",return;end
else
    localBytes=256*nl^2+64*nl*nq;
    if options.maxBytes<localBytes+192,error('mdemat:fem:MemoryBudget','The weighted DG cell exceeds maxBytes.');end
    for r=1:3,buffers{r}=mdemat.common.fem.internal.cooBuffer(ng,ng,(options.maxBytes-localBytes)/3,5*space.NMeshElements*nl^2);end
end
for e=1:space.NMeshElements
    geom=space.cellGeometry(e);T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);
    V=reshape(T.Values,nl,nq);W=w*abs(geom.Determinant);M=(conj(V).*W)*V.';ids=space.dofIndices(e);
    if ~isLoad
        X=geom.Origin+geom.Jacobian*xi;a=sample(weight,X,true);da=sample(derivative,X,false);
        grad=(conj(reshape(T.Gradients,nl,nq)).*W)*V.';ratio=(conj(V).*(W.*da./a))*V.';
        add(2,ids,c*(M\(grad-ratio)));add(3,ids,-c*(M\(grad+ratio)));
    end
    for lf=1:2
        face=mdemat.custom.dg.internal.recipeFace(space,geom,lf,p,partners);boundary=face.Neighbor==0;
        if isLoad&&~boundary,continue;end
        n=face.Normal;
        if isempty(options.penalty)
            [p11,p12,p21]=mdemat.custom.dg.internal.recipePenalty(penaltyType,sign(direction*n),face.Ratio,boundary);
        else
            [p11,p12,p21]=options.penalty(sign(direction*n),face.Ratio,boundary);
        end
        V=face.Values;W=face.Weights*n;a=sample(weight,face.Coordinates,true);
        if isLoad
            F=mdemat.custom.dg.internal.recipeTrace(options.func,face.Coordinates,face.LocalFace,'',options.args);
            load=c*(M\((conj(V).*W)*F));
            if size(G{2,1}{1},2)~=size(load,2)
                if nnz(G{2,1}{1}),error('mdemat:dg:BoundaryShape','Boundary field counts differ.');end
                G=repmat({{zeros(ng,size(load,2))}},2,2);
            end
            G{2,1}{1}(ids,:)=G{2,1}{1}(ids,:)+load;
            % The boundary jump is (u-g)/a, matching both 1/a factors
            % in the G11 matrix; this is not the A* cross-flux datum.
            penaltyLoad=c*(M\((conj(V).*(W./a.^2))*F));
            G{1,1}{1}(ids,:)=G{1,1}{1}(ids,:)+p11*penaltyLoad;
        elseif boundary
            add(2,ids,-c*(M\((conj(V).*W)*V.')));
            add(1,ids,c*p11*(M\((conj(V).*(W./a.^2))*V.')));
        else
            other=space.dofIndices(face.Neighbor);U=face.OtherValues;ap=sample(weight,face.OtherCoordinates,true);
            base=M\((conj(V).*W)*V.');
            add(2,ids,-c*(.5-p12)*base);add(2,other,-c*(.5+p12)*(M\((conj(V).*(W.*ap./a))*U.')));
            add(3,ids,c*(.5-p21)*base);add(3,other,c*(.5+p21)*(M\((conj(V).*(W.*a./ap))*U.')));
            add(1,ids,c*p11*(M\((conj(V).*(W./a.^2))*V.')));
            add(1,other,-c*p11*(M\((conj(V).*(W./(a.*ap)))*U.')));
        end
    end
end
if ~isLoad
    G{1,1}{1}=mdemat.common.fem.internal.cooFinish(buffers{1});G{1,2}{1}=mdemat.common.fem.internal.cooFinish(buffers{2});G{2,1}{1}=mdemat.common.fem.internal.cooFinish(buffers{3});
end
    function add(r,columns,local)
        current=buffers{r};buffers{r}=[];
        current=mdemat.common.fem.internal.cooAppend(current,ids,columns,local);buffers{r}=current;
    end
    function value=sample(callback,X,nonzero)
        if isa(callback,'function_handle'),value=callback(X,options.args{:});else,value=callback;end
        if ~isnumeric(value)||~isreal(value)||any(~isfinite(value(:)))||nonzero&&any(value(:)==0)
            if nonzero,error('mdemat:fem:InvalidWeight','Weight samples must be finite, real and nonzero.');else,error('mdemat:fem:WeightDerivative','Physical weight derivatives must be finite and real.');end
        end
        if isscalar(value),value=repmat(value,1,size(X,2));end
        if numel(value)~=size(X,2),error('mdemat:fem:InvalidWeight','A scalar weight sample is required per point.');end
        value=reshape(value,1,[]);
    end
end
