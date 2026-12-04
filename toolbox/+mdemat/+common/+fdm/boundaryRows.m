function constraints = boundaryRows(plan,specifications,options)
%BOUNDARYROWS Construct alpha*u+beta*dn(u)=g at nonperiodic nodal faces.
%   Each spec has Axis, Side, Alpha, Beta, Values. Face samples use ndgrid
%   order on the other axes. faceMasks explicitly select corner equations;
%   competing Neumann/Robin replacement rows otherwise raise an error.
arguments
    plan (1,1) struct
    specifications (1,:) struct
    options.faceMasks (1,:) cell = {}
    options.consistencyTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 64*eps
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
if isfield(plan,'Kind')&&isequal(plan.Kind,"generalized")
    args=namedargs2cell(options);
    constraints=mdemat.common.fdm.generalizedBoundaryRows(plan,specifications,args{:});return
end
[axes,shape,count]=fdmValidatePlan(plan);d=numel(shape);q=[];rows={};values={};ids=[];dirichlet=[];
if isempty(options.faceMasks),masks=cell(size(specifications));else,masks=options.faceMasks;end
if numel(masks)~=numel(specifications),error('mdemat:fdm:BoundaryMask','faceMasks must have one entry per specification.');end
indexer=mdemat.data.index.MultiIndexer(shape=shape,style='F');
for face=1:numel(specifications)
    s=specifications(face);
    if ~all(isfield(s,{'Axis','Side','Alpha','Beta','Values'}))||~isscalar(s.Axis)|| ...
            ~isreal(s.Axis)||~isfinite(s.Axis)||s.Axis~=fix(s.Axis)||s.Axis<1||s.Axis>d || ...
            ~isscalar(string(s.Side))||~ismember(string(s.Side),["lower","upper"])
        error('mdemat:fdm:BoundarySpec','Each boundary specification must identify a valid axis and side.');
    end
    axis=s.Axis;side=string(s.Side);
    if plan.Periodic(axis)||plan.Location(axis)~="node"
        error('mdemat:fdm:BoundaryLocation','Face equations require nonperiodic node samples; cell centers use ghost closure.');
    end
    tangent=setdiff(1:d,axis,'stable');tangentShape=shape(tangent);nf=prod(tangentShape);
    fdmBudget(8*(nf*(d+plan.Settings.BoundaryWidths(axis)+8)+count),options.maxBytes);
    multi=ones(nf,d);
    if ~isempty(tangent)
        faceIndexer=mdemat.data.index.MultiIndexer(shape=tangentShape,style='F');
        multi(:,tangent)=faceIndexer.generate(maxBytes=options.maxBytes);
    end
    position=1;if side=="upper",position=shape(axis);end
    multi(:,axis)=position;faceIds=indexer.multiToLinear(multi);
    alpha=faceCoefficient(s.Alpha,nf);beta=faceCoefficient(s.Beta,nf);
    if any(alpha==0&beta==0),error('mdemat:fdm:BoundarySpec','Alpha and Beta cannot both vanish.');end
    g=s.Values;
    if ~isnumeric(g)||~ismatrix(g)||~allfinite(g)
        error('mdemat:fdm:BoundaryValues','Boundary values must be finite face-by-field numeric values.');
    end
    if isscalar(g),g=repmat(g,nf,1);end
    if size(g,1)~=nf,error('mdemat:fdm:BoundaryValues','Boundary Values must have one row per face sample.');end
    if isempty(q),q=size(g,2);elseif q~=size(g,2),error('mdemat:fdm:BoundaryValues','Boundary field counts disagree.');end
    mask=masks{face};if isempty(mask),mask=true(nf,1);end
    if ~islogical(mask)||numel(mask)~=nf,error('mdemat:fdm:BoundaryMask','A face mask must be logical with one entry per face sample.');end
    selected=find(mask(:));derivativeWeights=[];localIds=[];
    if any(beta(selected)~=0)
        width=plan.Settings.BoundaryWidths(axis);
        if shape(axis)<width||width<2,error('mdemat:fdm:StencilWidth','Boundary derivative needs enough distinct axis samples.');end
        if side=="lower",localIds=1:width;normal=-1;else,localIds=shape(axis)-width+1:shape(axis);normal=1;end
        derivativeWeights=normal*mdemat.common.fdm.weights(axes{axis}(position),axes{axis}(localIds),1,maxBytes=options.maxBytes);
    end
    for local=selected(:).'
        isDirichlet=beta(local)==0;id=faceIds(local);existing=find(ids==id,1);
        if isDirichlet
            row=sparse(1,id,1,1,count);datum=g(local,:)/alpha(local);
        else
            coordinates=repmat(multi(local,:),numel(localIds),1);coordinates(:,axis)=localIds(:);
            sourceIds=indexer.multiToLinear(coordinates);
            % The sparse constructor sums the value and normal-derivative
            % contributions at their shared target; no indexed insertion.
            row=sparse(1,[sourceIds;id],[beta(local)*derivativeWeights;alpha(local)],1,count);
            datum=g(local,:);
        end
        if ~allfinite(row)||~allfinite(datum)
            error('mdemat:fdm:UnrepresentableBoundary','Boundary coefficients or normalized values exceed double range.');
        end
        if ~isempty(existing)
            if isDirichlet && dirichlet(existing) && norm(values{existing}-datum,Inf)<= ...
                    options.consistencyTolerance*max([1,norm(values{existing},Inf),norm(datum,Inf)])
                continue
            end
            error('mdemat:fdm:BoundaryConflict','Competing or inconsistent corner equations: select a faceMasks policy explicitly.');
        end
        ids(end+1,1)=id;dirichlet(end+1,1)=isDirichlet;rows{end+1,1}=row;values{end+1,1}=datum; %#ok<AGROW>
    end
end
if isempty(rows),C=sparse(0,count);g=zeros(0,1);else,C=vertcat(rows{:});g=vertcat(values{:});end
constraints=struct('Version',1,'Matrix',C,'Values',g,'RowIds',ids, ...
    'IsDirichlet',logical(dirichlet),'FixedIndices',ids(logical(dirichlet)), ...
    'FixedValues',g(logical(dirichlet),:));
end
function value=faceCoefficient(value,n)
if ~isnumeric(value)||~isreal(value)||~allfinite(value)||~isvector(value)
    error('mdemat:fdm:BoundarySpec','Alpha and Beta must be finite real scalar or face vectors.');
end
if isscalar(value),value=repmat(value,n,1);else,value=value(:);end
if numel(value)~=n,error('mdemat:fdm:BoundarySpec','Boundary coefficient size does not match the face.');end
end
