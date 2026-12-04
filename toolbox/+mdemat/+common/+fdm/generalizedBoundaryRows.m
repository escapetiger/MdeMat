function constraints=generalizedBoundaryRows(plan,specifications,options)
%GENERALIZEDBOUNDARYROWS alpha*u+beta*dn(u)=g on generalized FD nodes.
% Axis/Side selects a box face. Alternatively NodeIds and outward unit
% Normals (d-by-nface) describe a physical, non-axis-aligned boundary.
% Values/Alpha/Beta follow selected node order. faceMasks resolves competing
% corner derivative equations; consistent repeated Dirichlet data is shared.
arguments
    plan (1,1) struct
    specifications (1,:) struct
    options.faceMasks (1,:) cell = {}
    options.consistencyTolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 64*eps
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
if ~all(isfield(plan,{'Kind','Points','Bounds','Periodic','Indices','GradientWeights'}))||plan.Kind~="generalized"
    error('mdemat:fdm:InvalidPlan','Supply a prepared generalized finite-difference plan.');
end
d=size(plan.Points,1);n=size(plan.Points,2);masks=options.faceMasks;
if isempty(masks),masks=cell(size(specifications));end
if numel(masks)~=numel(specifications),error('mdemat:fdm:BoundaryMask','faceMasks must have one entry per specification.');end
rowIds=zeros(0,1);isDirichlet=false(0,1);rows={};data={};fields=[];
for k=1:numel(specifications)
    s=specifications(k);
    if ~all(isfield(s,{'Alpha','Beta','Values'})),error('mdemat:fdm:BoundarySpec','Boundary records require Alpha, Beta and Values.');end
    if isfield(s,'NodeIds')&&~isempty(s.NodeIds)
        ids=s.NodeIds(:);
        if ~isnumeric(ids)||~isreal(ids)||~allfinite(ids)||any(ids<1|ids>n|ids~=fix(ids))||numel(unique(ids))~=numel(ids)
            error('mdemat:fdm:BoundarySpec','NodeIds must be distinct valid generalized node indices.');
        end
        normals=zeros(d,numel(ids));
        if isfield(s,'Normals')&&~isempty(s.Normals),normals=s.Normals;end
    else
        if ~all(isfield(s,{'Axis','Side'}))||~isnumeric(s.Axis)||~isscalar(s.Axis)|| ...
                ~isreal(s.Axis)||~isfinite(s.Axis)||s.Axis~=fix(s.Axis)||s.Axis<1||s.Axis>d|| ...
                ~isscalar(string(s.Side))||~ismember(string(s.Side),["lower","upper"])
            error('mdemat:fdm:BoundarySpec','Identify an Axis/Side or explicit NodeIds.');
        end
        axis=s.Axis;
        if plan.Periodic(axis),error('mdemat:fdm:BoundaryLocation','Periodic axes have no exterior boundary equations.');end
        side=1;normal=-1;if string(s.Side)=="upper",side=2;normal=1;end
        tolerance=128*eps(max(abs(plan.Bounds(:,axis))));
        ids=find(abs(plan.Points(axis,:)-plan.Bounds(side,axis))<=tolerance).';
        normals=zeros(d,numel(ids));normals(axis,:)=normal;
    end
    nf=numel(ids);alpha=coefficient(s.Alpha,nf);beta=coefficient(s.Beta,nf);
    if any(alpha==0&beta==0),error('mdemat:fdm:BoundarySpec','Alpha and Beta cannot both vanish.');end
    if any(beta~=0)&&(~isnumeric(normals)||~isreal(normals)||~isequal(size(normals),[d,nf])|| ...
            ~allfinite(normals)||any(abs(vecnorm(normals)-1)>1e-10))
        error('mdemat:fdm:BoundarySpec','Normal derivative data requires outward unit Normals with d-by-nface shape.');
    end
    if any(beta~=0),normals=double(normals);end
    values=s.Values;
    if ~isnumeric(values)||~ismatrix(values)||~allfinite(values),error('mdemat:fdm:BoundaryValues','Values must be finite face-by-field data.');end
    values=double(values);if isscalar(values),values=repmat(values,nf,1);end
    if size(values,1)~=nf,error('mdemat:fdm:BoundaryValues','Values must follow the selected generalized node order.');end
    if isempty(fields),fields=size(values,2);elseif fields~=size(values,2),error('mdemat:fdm:BoundaryValues','Boundary field counts disagree.');end
    mask=masks{k};if isempty(mask),mask=true(nf,1);end
    if ~islogical(mask)||numel(mask)~=nf,error('mdemat:fdm:BoundaryMask','A mask requires one logical per face node.');end
    for local=reshape(find(mask(:)),1,[])
        id=ids(local);essential=beta(local)==0;existing=find(rowIds==id,1);
        if essential
            row=sparse(1,id,1,1,n);value=values(local,:)/alpha(local);
        else
            gradient=plan.GradientWeights{id}*normals(:,local);
            row=sparse(1,[plan.Indices{id};id],[beta(local)*gradient;alpha(local)],1,n);
            value=values(local,:);
        end
        if ~allfinite(row)||~allfinite(value),error('mdemat:fdm:UnrepresentableBoundary','Boundary rows exceed the representable range.');end
        if ~isempty(existing)
            if essential&&isDirichlet(existing)&&norm(data{existing}-value,Inf)<= ...
                    options.consistencyTolerance*max([1,norm(data{existing},Inf),norm(value,Inf)])
                continue
            end
            error('mdemat:fdm:BoundaryConflict','Competing corner equations require an explicit faceMasks policy.');
        end
        rowIds(end+1,1)=id;isDirichlet(end+1,1)=essential;rows{end+1,1}=row;data{end+1,1}=value; %#ok<AGROW>
        fdmBudget(32*sum(cellfun(@nnz,rows))+32*n+16*numel(rowIds)*max(1,fields),options.maxBytes);
    end
end
if isempty(rows),matrix=sparse(0,n);values=zeros(0,1);else,matrix=vertcat(rows{:});values=vertcat(data{:});end
constraints=struct('Version',1,'Matrix',matrix,'Values',values,'RowIds',rowIds, ...
    'IsDirichlet',isDirichlet,'FixedIndices',rowIds(isDirichlet),'FixedValues',values(isDirichlet,:));
end
function x=coefficient(x,n)
if ~isnumeric(x)||~isreal(x)||~isvector(x)||~allfinite(x),error('mdemat:fdm:BoundarySpec','Alpha and Beta must be finite real face data.');end
x=double(x);
if isscalar(x),x=repmat(x,n,1);else,x=x(:);end
if numel(x)~=n,error('mdemat:fdm:BoundarySpec','Boundary coefficient counts disagree.');end
end
