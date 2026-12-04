function [A,b,recovery] = applyBoundary(A,b,constraints,options)
%APPLYBOUNDARY Eliminate Dirichlet DOFs or explicitly replace boundary rows.
%   Matrix-free records use Size=[N N], Apply=@(u)... and optionally Adjoint.
%   Recovery contains only Size/FreeIndices/FixedIndices; reconstruct using
%   U(recovery.FreeIndices,:)=z, U(recovery.FixedIndices,:)=constraints.FixedValues.
%   Optional declared nullspaces test compatibility with the ACTUAL system.
arguments
    A
    b (:,:) double {mustBeFinite}
    constraints (1,1) struct
    options.method (1,1) string {mustBeMember(options.method,["eliminate","replaceRows"])} = "eliminate"
    options.leftNullspace (:,:) double {mustBeFinite} = zeros(0,0)
    options.rightNullspace (:,:) double {mustBeFinite} = zeros(0,0)
    options.gauge (:,:) double {mustBeFinite} = zeros(0,0)
    options.compatibilityTolerance (1,1) double {mustBeReal,mustBeFinite,mustBePositive} = 1e-10
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
n=size(b,1);q=size(b,2);numeric=isnumeric(A);
if numeric
    if ~ismatrix(A)||~isequal(size(A),[n,n])||~allfinite(A)
        error('mdemat:fdm:BoundarySystem','A must be a finite square matrix matching b.');
    end
else
    if ~isstruct(A)||~isscalar(A)||~all(isfield(A,{'Size','Apply'}))||~isequal(A.Size,[n,n])||~isa(A.Apply,'function_handle')
        error('mdemat:fdm:BoundarySystem','Matrix-free systems require Size and Apply.');
    end
    if isfield(A,'Adjoint')&&~isempty(A.Adjoint)&&~isa(A.Adjoint,'function_handle')
        error('mdemat:fdm:BoundarySystem','Adjoint must be a function handle when supplied.');
    end
end
if ~all(isfield(constraints,{'Version','Matrix','Values','RowIds','IsDirichlet','FixedIndices','FixedValues'}))|| ...
        constraints.Version~=1||size(constraints.Matrix,2)~=n||~allfinite(constraints.Matrix)|| ...
        size(constraints.Values,1)~=size(constraints.Matrix,1)||size(constraints.Values,2)~=q|| ...
        ~allfinite(constraints.Values)||numel(constraints.RowIds)~=size(constraints.Matrix,1)|| ...
        numel(unique(constraints.RowIds))~=numel(constraints.RowIds)|| ...
        any(constraints.RowIds<1|constraints.RowIds>n|constraints.RowIds~=fix(constraints.RowIds))
    error('mdemat:fdm:BoundaryConstraints','Invalid boundary constraints record or RHS count.');
end
fdmBudget(48*n*q+32*nnz(constraints.Matrix),options.maxBytes);
if options.method=="eliminate"
    if ~all(constraints.IsDirichlet),error('mdemat:fdm:BoundaryMethod','Elimination requires exclusively Dirichlet equations.');end
    fixed=constraints.FixedIndices(:);g=constraints.FixedValues;free=setdiff((1:n).',fixed,'stable');
    if ~isequal(fixed,constraints.RowIds(:))||~isequal(size(g),[numel(fixed),q])|| ...
            ~isequal(constraints.Matrix,sparse(1:numel(fixed),fixed,1,numel(fixed),n))|| ...
            ~isequal(g,constraints.Values)
        error('mdemat:fdm:BoundaryConstraints','Dirichlet selector and data must agree with FixedIndices/FixedValues.');
    end
    lift=zeros(n,q,'like',b);lift(fixed,:)=g;
    if numeric
        b=b(free,:)-A(free,:)*lift;A=A(free,free);
    else
        original=A;shift=original.Apply(lift);validateAction(shift,n,q);b=b(free,:)-shift(free,:);
        A=struct('Size',[numel(free),numel(free)],'Apply',@(z) restricted(original.Apply,z,free,n));
        if isfield(original,'Adjoint')&&~isempty(original.Adjoint)
            A.Adjoint=@(z) restricted(original.Adjoint,z,free,n);
        end
    end
    recovery=struct('Version',1,'Size',n,'FreeIndices',free,'FixedIndices',fixed);
else
    rows=constraints.RowIds(:);C=constraints.Matrix;g=constraints.Values;
    if numeric,A(rows,:)=C;else
        original=A;A=struct('Size',[n,n],'Apply',@(u) replaced(original.Apply,u,C,rows,n));
        if isfield(original,'Adjoint')&&~isempty(original.Adjoint)
            A.Adjoint=@(v) replacedAdjoint(original.Adjoint,v,C,rows,n);
        end
    end
    b(rows,:)=g;recovery=struct('Version',1,'Size',n,'FreeIndices',(1:n).','FixedIndices',zeros(0,1));
end
validateNullspaces(A,b,options.leftNullspace,options.rightNullspace,options.gauge,options.compatibilityTolerance);
end
function y=restricted(action,z,free,n)
u=zeros(n,size(z,2),'like',z);u(free,:)=z;y=action(u);validateAction(y,n,size(z,2));y=y(free,:);
end
function y=replaced(action,u,C,rows,n)
y=action(u);validateAction(y,n,size(u,2));y(rows,:)=C*u;
end
function y=replacedAdjoint(action,v,C,rows,n)
w=v;w(rows,:)=0;y=action(w);validateAction(y,n,size(v,2));y=y+C'*v(rows,:);
end
function validateAction(value,n,q)
if ~isnumeric(value)||~isequal(size(value),[n,q])||~allfinite(value)
    error('mdemat:fdm:BoundaryAction','Matrix-free action returned an invalid field.');
end
end
function validateNullspaces(A,b,ZL,ZR,G,tol)
n=size(b,1);
if isempty(ZL)&&isempty(ZR)&&isempty(G),return;end
if size(ZL,1)~=n||size(ZR,1)~=n||isempty(ZL)||size(ZL,2)~=size(ZR,2)|| ...
        size(G,2)~=n||size(G,1)~=size(ZR,2)
    error('mdemat:fdm:Nullspace','Declare matching left/right bases and one independent gauge per null mode.');
end
if isnumeric(A),right=A*ZR;left=A'*ZL;scale=max(1,norm(A,1));else
    if ~isfield(A,'Adjoint')||isempty(A.Adjoint),error('mdemat:fdm:MissingAdjoint','Left-nullspace verification requires an adjoint action.');end
    right=A.Apply(ZR);left=A.Adjoint(ZL);scale=max(1,norm(ZR,'fro')+norm(ZL,'fro'));
end
if norm(right,'fro')>tol*scale*max(1,norm(ZR,'fro'))||norm(left,'fro')>tol*scale*max(1,norm(ZL,'fro'))
    error('mdemat:fdm:Nullspace','The declared bases are not nullspaces of the boundary-treated system.');
end
if norm(ZL'*b,'fro')>tol*max(1,norm(ZL,'fro')*norm(b,'fro'))
    error('mdemat:fdm:IncompatibleForcing','Forcing violates the declared actual left-nullspace compatibility.');
end
if rank(ZL)<size(ZL,2)
    error('mdemat:fdm:Nullspace','The declared left nullspace columns must be independent.');
end
if rank(G*ZR)<size(ZR,2),error('mdemat:fdm:Gauge','Gauge does not determine every declared right null mode.');end
end
