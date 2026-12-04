classdef GeneralizedLaplacianOperator < handle
    %GENERALIZEDLAPLACIANOPERATOR Polynomial-exact nodal differences on simplices.
    %   At x_i, P(j,alpha)=((x_j-x_i)/h)^alpha/alpha!. Weighted least
    %   squares defines derivative weights by P'*w=ell. Candidates come
    %   from the smallest sufficient topological K-ring, then are sorted by
    %   physical distance. Thin SVD detects rank loss; further rings are
    %   added without crossing disconnected components or reducing p.
    %   This is a generalized finite difference method, not an FEM fallback.
    %   Periodic vertex equivalence is explicit in Plan.MeshVertexToNode.
    %   Translated stencil images may refer to the same periodic unknown.
    %   Polynomial consistency alone does not certify a discrete maximum
    %   principle, dissipativity, or stability of an explicit time method.
    properties (SetAccess=private)
        Settings
        NRows
        IsPrepared = false
    end
    properties (Dependent,SetAccess=private)
        Grid
        Mesh
        Plan
        Shape
    end
    properties (Access=private)
        Descriptor
        Points
        VertexToNode
        Bounds
        Adjacency
        PreparedPlan = []
        PreparedIdentity = []
        MatrixCache = []
        Running = false
    end
    methods
        function obj=GeneralizedLaplacianOperator(mesh,options)
            arguments
                mesh (1,1) mdemat.data.mesh.Triangulation
                options.location (1,:) string = "node"
                options.periodic (1,:) logical = false
                options.widths (1,:) double = 3
                options.boundaryWidths (1,:) double = []
                options.axisClosures (1,:) cell = {}
                options.polynomialDegree (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 2
                options.neighborCount (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
                options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
            end
            d=mesh.NDims;
            if d>3||options.polynomialDegree<2||options.polynomialDegree>4
                error('mdemat:fdm:GeneralizedDegree','Generalized Laplacians support dimensions 1--3 and polynomial degrees 2--4.');
            end
            if ~all(options.location=="node")||~ismember(numel(options.location),[1,d])
                error('mdemat:fdm:GeneralizedLocation','Generalized differences use mesh vertices (location="node").');
            end
            if any(options.widths~=3)||~isempty(options.boundaryWidths)||any(~cellfun(@isempty,options.axisClosures))
                error('mdemat:fdm:GeneralizedStencil','Use polynomialDegree/neighborCount for generalized differences; Cartesian widths and ghost closures do not apply.');
            end
            if ~ismember(numel(options.periodic),[1,d])||numel(options.neighborCount)>1
                error('mdemat:fdm:GeneralizedSettings','Periodicity has one flag per axis and neighborCount is scalar.');
            end
            options.periodic=reshape(options.periodic,1,[]);
            if isscalar(options.periodic),options.periodic=repmat(options.periodic,1,d);end
            obj.Descriptor=mdemat.data.mesh.describeRepresentation(mesh);
            obj.Settings=options;
            obj.Bounds=reshape(mesh.BBox,2,d);
            [obj.Points,obj.VertexToNode]=canonicalNodes(mesh.Vertices,obj.Bounds,options.periodic);
            obj.NRows=size(obj.Points,2);
            fdmBudget(64*numel(mesh.Vertices)+32*obj.NRows,options.maxBytes);
            obj.Adjacency=nodalAdjacency(mesh.Elements,obj.VertexToNode,obj.NRows,options.maxBytes);
        end
        function value=get.Grid(obj),value=mdemat.data.mesh.restoreRepresentation(obj.Descriptor);end
        function value=get.Mesh(obj),value=obj.Grid;end
        function value=get.Shape(obj),value=obj.NRows;end
        function value=get.Plan(obj)
            obj.prepare();value=obj.PreparedPlan;value.Grid=obj.Grid;
        end
        function identity=algorithmIdentity(obj)
            identity=struct('Class',class(obj),'Version',1,'PolynomialDegree',obj.Settings.polynomialDegree, ...
                'NeighborCount',obj.Settings.neighborCount,'Parameters',obj.algorithmParameters());
        end
    end
    methods (Sealed)
        function prepare(obj)
            guard=obj.operationScope(); %#ok<NASGU>
            identity=obj.algorithmIdentity();
            if obj.IsPrepared&&isequaln(identity,obj.PreparedIdentity),return;end
            candidate=obj.buildPlan(obj.Points,obj.Bounds,obj.Settings);
            obj.validatePlan(candidate);
            if ~isequaln(identity,obj.algorithmIdentity())
                error('mdemat:fdm:ConfigurationChanged','Generalized stencil settings changed during preparation.');
            end
            candidate.MeshVertexToNode=obj.VertexToNode;
            obj.PreparedPlan=candidate;obj.PreparedIdentity=identity;
            obj.MatrixCache=[];obj.IsPrepared=true;
        end
        function matrix=matrix(obj)
            obj.prepare();guard=obj.operationScope(); %#ok<NASGU>
            if ~isempty(obj.MatrixCache),matrix=obj.MatrixCache;return;end
            matrix=obj.assembleLaplacian(obj.PreparedPlan);
            obj.validateAction(matrix,[obj.NRows,obj.NRows]);obj.requireIdentity();
            obj.MatrixCache=matrix;
        end
        function values=apply(obj,field,options)
            arguments
                obj
                field (:,:) double {mustBeFinite}
                options.operation (1,1) string {mustBeMember(options.operation,["normal","transpose","adjoint"])} = "normal"
            end
            obj.prepare();guard=obj.operationScope(); %#ok<NASGU>
            if size(field,1)~=obj.NRows,error('mdemat:fdm:Shape','Fields require one row per generalized node.');end
            fdmBudget(48*numel(field),obj.Settings.maxBytes);
            values=obj.applyLaplacian(obj.PreparedPlan,field,options.operation);
            obj.validateAction(values,size(field));obj.requireIdentity();
        end
        function reset(obj)
            guard=obj.operationScope(); %#ok<NASGU>
            obj.PreparedPlan=[];obj.PreparedIdentity=[];obj.MatrixCache=[];obj.IsPrepared=false;
        end
    end
    methods (Access=protected)
        function plan=buildPlan(obj,points,bounds,settings)
            plan=generalizedPlan(points,bounds,settings,obj.Adjacency);
        end
        function matrix=assembleLaplacian(obj,plan)
            matrix=stencilMatrix(plan.Indices,plan.LaplacianWeights,obj.NRows,obj.Settings.maxBytes);
        end
        function values=applyLaplacian(obj,plan,field,operation)
            if operation~="normal"
                matrix=obj.assembleLaplacian(plan);
                if operation=="transpose",values=matrix.'*field;else,values=matrix'*field;end
                return
            end
            values=zeros(size(field),'like',field);
            for i=1:obj.NRows,values(i,:)=plan.LaplacianWeights{i}.'*field(plan.Indices{i},:);end
        end
        function parameters=algorithmParameters(~),parameters=struct();end
    end
    methods (Access=private)
        function guard=operationScope(obj)
            if obj.Running,error('mdemat:fdm:Busy','An active generalized difference method cannot be reentered or reset.');end
            obj.Running=true;guard=onCleanup(@()obj.endOperation());
        end
        function endOperation(obj),obj.Running=false;end
        function requireIdentity(obj)
            if ~isequaln(obj.PreparedIdentity,obj.algorithmIdentity())
                error('mdemat:fdm:ConfigurationChanged','Generalized stencil settings changed during an operation.');
            end
        end
        function validateAction(~,value,shape)
            if ~isa(value,'double')||~isequal(size(value),shape)||~allfinite(value)
                error('mdemat:fdm:Candidate','A generalized difference stage returned invalid fields.');
            end
        end
        function validatePlan(obj,plan)
            names={'Kind','Points','Bounds','Location','Periodic','AxisExtensions','Indices','LaplacianWeights','GradientWeights','MomentResidual','Settings'};
            if ~isstruct(plan)||~isscalar(plan)||~all(isfield(plan,names))||plan.Kind~="generalized"|| ...
                    ~isequal(plan.Points,obj.Points)||~isequal(plan.Bounds,obj.Bounds)|| ...
                    ~isequal(plan.Location,repmat("node",1,size(obj.Points,1)))|| ...
                    ~isequaln(plan.Settings,obj.Settings)|| ...
                    ~isequal(plan.Periodic,obj.Settings.periodic)||numel(plan.Indices)~=obj.NRows|| ...
                    numel(plan.LaplacianWeights)~=obj.NRows||numel(plan.GradientWeights)~=obj.NRows
                error('mdemat:fdm:InvalidPlan','A generalized method stage changed its declared node layout.');
            end
            d=size(obj.Points,1);
            for i=1:obj.NRows
                ids=plan.Indices{i};weights=plan.LaplacianWeights{i};gradient=plan.GradientWeights{i};
                if ~isnumeric(ids)||~iscolumn(ids)||any(ids<1|ids>obj.NRows|ids~=fix(ids))|| ...
                        ~isa(weights,'double')||~isequal(size(weights),size(ids))||~allfinite(weights)|| ...
                        ~isa(gradient,'double')||~isequal(size(gradient),[numel(ids),d])||~allfinite(gradient)
                    error('mdemat:fdm:InvalidPlan','Each generalized stencil requires finite weights and valid node indices.');
                end
            end
        end
    end
end

function [points,mapping]=canonicalNodes(vertices,bounds,periodic)
coordinates=double(vertices);d=size(coordinates,2);
if ~any(periodic)
    points=coordinates.';mapping=(1:size(vertices,1)).';return
end
if size(unique(coordinates,'rows'),1)~=size(coordinates,1)
    error('mdemat:fdm:GeneralizedPeriodicity','Periodic vertex coordinates require an unambiguous translated pairing.');
end
for axis=1:d
    if ~periodic(axis),continue;end
    tolerance=128*eps(max(abs(bounds(:,axis))));
    upper=find(abs(vertices(:,axis)-bounds(2,axis))<=tolerance);
    lower=find(abs(vertices(:,axis)-bounds(1,axis))<=tolerance);
    if numel(upper)~=numel(lower)
        error('mdemat:fdm:GeneralizedPeriodicity','Opposite periodic vertex sets must match by translation.');
    end
    targets=zeros(numel(upper),1);
    for j=1:numel(upper)
        translated=double(vertices(upper(j),:));translated(axis)=bounds(1,axis);
        [distance,index]=min(max(abs(double(vertices(lower,:))-translated),[],2));
        if distance>tolerance
            error('mdemat:fdm:GeneralizedPeriodicity','Opposite periodic vertices lack a translated partner.');
        end
        targets(j)=lower(index);coordinates(upper(j),:)=double(vertices(targets(j),:));
    end
    if numel(unique(targets))~=numel(targets)
        error('mdemat:fdm:GeneralizedPeriodicity','Periodic vertex translation must be a bijection.');
    end
end
for axis=1:d
    if ~periodic(axis),continue;end
    tolerance=128*eps(max(abs(bounds(:,axis))));
    upper=abs(coordinates(:,axis)-bounds(2,axis))<=tolerance;
    coordinates(upper,axis)=bounds(1,axis);
end
[coordinates,~,mapping]=unique(coordinates,'rows','stable');points=coordinates.';
end

function plan=generalizedPlan(points,bounds,settings,adjacency)
d=size(points,1);n=size(points,2);p=settings.polynomialDegree;
exponents=totalDegreeExponents(d,p);
nb=size(exponents,1);neighbors=settings.neighborCount;divisor=prod(factorial(exponents),2);
first=zeros(nb,d);second=zeros(nb,1);
for axis=1:d
    one=zeros(1,d);one(axis)=1;
    first(all(exponents==one,2),axis)=1;second(all(exponents==2*one,2))=1;
end
if isempty(neighbors),neighbors=2*nb;end
if neighbors<nb,error('mdemat:fdm:GeneralizedStencil','neighborCount must cover the full polynomial space.');end
baseNeighbors=neighbors;
axes=cell(1,d);
for j=1:d
    if settings.periodic(j),axes{j}=-1:1;else,axes{j}=0;end
end
shifts=cell(1,d);[shifts{:}]=ndgrid(axes{:});count=numel(shifts{1});
fdmBudget(32*(numel(points)*count+nb^2)+64*n*min(neighbors,n*count)*(d+2),settings.maxBytes);
images=zeros(d,n*count);nodeIds=repmat((1:n).',count,1);lengths=diff(bounds,1,1).';
for j=1:count
    translation=zeros(d,1);for axis=1:d,translation(axis)=shifts{axis}(j)*lengths(axis);end
    images(:,(j-1)*n+(1:n))=points+translation;
end
indices=cell(n,1);laplacian=cell(n,1);gradients=cell(n,1);residual=zeros(n,1);
for i=1:n
    neighbors=baseNeighbors;
    reached=false(n,1);reached(i)=true;frontier=i;target=min(neighbors,n);accepted=false;
    while true
        while nnz(reached)<target&&~isempty(frontier)
            [~,next]=find(adjacency(frontier,:));next=unique(next);next=next(~reached(next));
            reached(next)=true;frontier=next;
        end
        eligible=find(reached(nodeIds));delta=images(:,eligible)-points(:,i);
        distances=sum(delta.^2,1);[distances,localOrder]=sort(distances,'ascend');order=eligible(localOrder);
        k=min(numel(order),neighbors);
        selected=order(1:k);h=sqrt(distances(k));
        if h==0||~isfinite(h),error('mdemat:fdm:GeneralizedGeometry','A stencil needs representably separated vertices.');end
        Z=(images(:,selected)-points(:,i)).'/h;P=ones(k,nb);
        for a=1:nb
            for axis=1:d,P(:,a)=P(:,a).*Z(:,axis).^exponents(a,axis);end
            P(:,a)=P(:,a)/divisor(a);
        end
        rootWeight=exp(-2*distances(1:k).'/h^2);
        V=P.*rootWeight;[U,S,Q]=svd(V,'econ');singular=diag(S);
        if numel(singular)==nb&&singular(end)>128*eps*max(size(V))*singular(1)
            ell=[first/h,second/h^2];
            weights=rootWeight.*(U*((Q'*ell)./singular));
            residual(i)=norm(P'*weights-ell,'fro')/max(1,norm(ell,'fro'));
            accepted=allfinite(weights)&&residual(i)<=1e-8;
            if accepted,break;end
        end
        if k<numel(order)
            neighbors=min(numel(order),max(k+1,ceil(1.5*k)));target=nnz(reached);
            fdmBudget(32*neighbors*nb+64*n*neighbors*(d+2),settings.maxBytes);
            continue
        end
        if isempty(frontier),break;end
        [~,next]=find(adjacency(frontier,:));next=unique(next);next=next(~reached(next));
        if isempty(next),break;end
        reached(next)=true;frontier=next;target=max(target+1,nnz(reached));
        neighbors=max(neighbors,ceil(1.5*k));
        fdmBudget(32*neighbors*nb+64*n*neighbors*(d+2),settings.maxBytes);
    end
    if ~accepted,error('mdemat:fdm:GeneralizedRank','Node %d has no numerically unisolvent degree-%d neighborhood.',i,p);end
    indices{i}=nodeIds(selected);laplacian{i}=weights(:,d+1);gradients{i}=weights(:,1:d);
end
plan=struct('Kind',"generalized",'Points',points,'Bounds',bounds,'Location',repmat("node",1,d), ...
    'Periodic',settings.periodic,'AxisExtensions',{cell(1,d)},'Indices',{indices}, ...
    'LaplacianWeights',{laplacian},'GradientWeights',{gradients},'MomentResidual',residual,'Settings',settings);
end

function adjacency=nodalAdjacency(elements,mapping,n,maxBytes)
local=size(elements,2);entries=size(elements,1)*local*(local-1);
fdmBudget(24*entries+32*n,maxBytes);rows=zeros(entries,1);columns=rows;offset=0;
for i=1:local
    for j=1:local
        if i==j,continue;end
        slots=offset+(1:size(elements,1));rows(slots)=mapping(elements(:,i));columns(slots)=mapping(elements(:,j));offset=offset+numel(slots);
    end
end
adjacency=spones(sparse(rows,columns,1,n,n));
end

function exponents=totalDegreeExponents(d,p)
axes=repmat({0:p},1,d);blocks=cell(1,d);[blocks{:}]=ndgrid(axes{:});
exponents=zeros(numel(blocks{1}),d);
for j=1:d,exponents(:,j)=blocks{j}(:);end
exponents=exponents(sum(exponents,2)<=p,:);
end

function matrix=stencilMatrix(indices,weights,n,maxBytes)
entries=sum(cellfun(@numel,indices));fdmBudget(48*entries+16*(n+1),maxBytes);
row=zeros(entries,1);column=row;value=row;position=0;
for i=1:n
    slots=position+(1:numel(indices{i}));row(slots)=i;column(slots)=indices{i};value(slots)=weights{i};position=position+numel(slots);
end
matrix=sparse(row,column,value,n,n);
end
