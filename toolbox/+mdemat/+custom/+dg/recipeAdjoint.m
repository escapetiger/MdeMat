function G=recipeAdjoint(space,bcType,penaltyType,field,fluxDirection,options)
%RECIPEADJOINT Physical LDG adjoint pair for scalar recipe-defined L2 spaces.
% D12 is weak divergence. DifferentialForm fixes D21 independently of the
% representation: conservative div(A*u), or cellwise A_K*grad(u) for numeric
% constant cell pages. Each raw residual row uses its physical mass.
arguments
    space
    bcType
    penaltyType (2,2) cell
    field
    fluxDirection
    options.differentialForm (1,1) string {mustBeMember(options.differentialForm,["conservative","advective"])} = "conservative"
    options.func = []
    options.mode = ''
    options.args cell = {}
    options.penalty = []
    options.maxBytes (1,1) double {mustBePositive} = 128*1024^2
end
if space.Conformity~="L2"||space.Element.ValueShape~=1||isempty(space.Element.Recipe)
    error('mdemat:dg:RecipeSpace','The physical DG backend requires a scalar recipe-defined L2 space.');
end
isLoad=~isempty(options.func);d=space.NDims;nl=space.NLocalDofs;ng=space.NGlobalDofs;
partners=mdemat.custom.dg.internal.recipePeriodicPartners(space,bcType);degree=2*space.Element.EmbeddedSuperdegree+4;
[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,degree);nq=numel(w);
localBytes=64*(d+1)*nl^2+32*nl*d*nq;
if options.maxBytes<localBytes+64*3*d,error('mdemat:fem:MemoryBudget','A physical DG cell exceeds maxBytes.');end
G=repmat({repmat({sparse(ng,ng)},1,d)},2,2);slots=[1,1;1,2;2,1];buffers=cell(3,d);
if isLoad
    faceFull=string(options.mode)=="face_full";fieldCount=[];count=d;if faceFull,count=numel(space.Element.Recipe.Entities{d});end
    G=repmat({repmat({zeros(ng,1)},1,count)},2,2);
    if faceFull,for i=1:2,for j=1:2,for q=1:count,G{i,j}{q}=repmat({zeros(ng,1)},1,d);end;end;end;end
    if string(bcType)=="periodic",return;end
else
    expected=space.NMeshElements*nl^2*(1+2*numel(space.Element.Recipe.Entities{d}));
    for a=1:3,for r=1:d
        buffers{a,r}=mdemat.common.fem.internal.cooBuffer(ng,ng,(options.maxBytes-localBytes)/(3*d),expected);
    end;end
end
for e=1:space.NMeshElements
    geom=space.cellGeometry(e);T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);
    V=reshape(T.Values,nl,nq);W=w*abs(geom.Determinant);M=(conj(V).*W)*V.';ids=space.dofIndices(e);
    if ~isLoad
        X=geom.Origin+geom.Jacobian*xi;A=mdemat.custom.dg.internal.recipeTensor(field,X,d,space.NMeshElements,e,options.args);
        for r=1:d
            v12=-(conj(reshape(T.Gradients(:,1,r,:),nl,nq)).*W)*V.';v21=zeros(nl,nl,'like',A);
            for j=1:d
                v21=v21-(conj(reshape(T.Gradients(:,1,j,:),nl,nq)).*(W.*reshape(A(r,j,:),1,nq)))*V.';
            end
            add(2,r,ids,M\v12);add(3,r,ids,M\v21);
        end
    end
    for lf=1:numel(geom.Entities{d})
        face=mdemat.custom.dg.internal.recipeFace(space,geom,lf,degree,partners);boundary=face.Neighbor==0;
        if isLoad&&~boundary,continue;end
        side=sign(fluxDirection(:).'*face.Normal);
        if isempty(options.penalty)
            [p11,p12,p21]=mdemat.custom.dg.internal.recipePenalty(penaltyType,side,face.Ratio,boundary);
        else
            [p11,p12,p21]=options.penalty(side,face.Ratio,boundary);
        end
        % The scalar switch returns side*tau. A vector numerical flux needs
        % tau*n_r, not the same oriented scalar in every component. Their
        % contraction is tau*|n|^2 (or tau*n'*A*n on the physical boundary).
        % Reusing scalar side*tau in every component would introduce
        % sign(b.n)*sum(n_r), which can be negative on simplex faces.
        V=face.Values;W=face.Weights;n=face.Normal;nfq=numel(W);
        normalPenalty=p11*side*n;
        A=mdemat.custom.dg.internal.recipeTensor(field,face.Coordinates,d,space.NMeshElements,e,options.args);
        if isLoad
            trace=mdemat.custom.dg.internal.recipeTrace(options.func,face.Coordinates,face.LocalFace,options.mode,options.args);
            for r=1:d
                cn=reshape(sum(A(r,:,:).*reshape(n,1,d,1),2),1,nfq);
                load=M\((conj(V).*(W.*cn))*trace);target=r;
                if string(options.mode)=="face_full",target=face.LocalFace;end
                ensureFields(size(load,2));
                if faceFull
                    G{2,1}{target}{r}(ids,:)=G{2,1}{target}{r}(ids,:)+load;
                    G{1,1}{target}{r}(ids,:)=G{1,1}{target}{r}(ids,:)+normalPenalty(r)*load;
                else
                    G{2,1}{target}(ids,:)=G{2,1}{target}(ids,:)+load;
                    G{1,1}{target}(ids,:)=G{1,1}{target}(ids,:)+normalPenalty(r)*load;
                end
            end
        elseif boundary
            for r=1:d
                cn=reshape(sum(A(r,:,:).*reshape(n,1,d,1),2),1,nfq);
                add(2,r,ids,M\((conj(V).*(W*n(r)))*V.'));
                add(1,r,ids,-normalPenalty(r)*(M\((conj(V).*(W.*cn))*V.')));
            end
        else
            other=space.dofIndices(face.Neighbor);U=face.OtherValues;
            if options.differentialForm=="advective"
                Ap=A;
            else
                Ap=mdemat.custom.dg.internal.recipeTensor(field,face.OtherCoordinates,d,space.NMeshElements,face.Neighbor,options.args);
            end
            for r=1:d
                self12=M\((conj(V).*(W*n(r)))*V.');other12=M\((conj(V).*(W*n(r)))*U.');
                cn=reshape(sum(A(r,:,:).*reshape(n,1,d,1),2),1,nfq);
                cnp=reshape(sum(Ap(r,:,:).*reshape(n,1,d,1),2),1,nfq);
                self21=M\((conj(V).*(W.*cn))*V.');other21=M\((conj(V).*(W.*cnp))*U.');
                add(2,r,ids,(.5-p12)*self12);add(2,r,other,(.5+p12)*other12);
                add(3,r,ids,(.5-p21)*self21);add(3,r,other,(.5+p21)*other21);
                add(1,r,ids,-normalPenalty(r)*self12);add(1,r,other,normalPenalty(r)*other12);
            end
        end
    end
end
if ~isLoad
    for a=1:3,for r=1:d,G{slots(a,1),slots(a,2)}{r}=mdemat.common.fem.internal.cooFinish(buffers{a,r});end;end
end
    function add(slot,r,columns,local)
        current=buffers{slot,r};buffers{slot,r}=[];
        current=mdemat.common.fem.internal.cooAppend(current,ids,columns,local);buffers{slot,r}=current;
    end
    function ensureFields(fields)
        if ~isempty(fieldCount)
            if fieldCount~=fields,error('mdemat:dg:BoundaryShape','Boundary field count changed between facets.');end
            return
        end
        fieldCount=fields;
        for blockRow=1:2
            for blockColumn=1:2
                for outputSlot=1:count
                    if faceFull
                        G{blockRow,blockColumn}{outputSlot}=repmat({zeros(ng,fields)},1,d);
                    else
                        G{blockRow,blockColumn}{outputSlot}=zeros(ng,fields);
                    end
                end
            end
        end
    end
end
