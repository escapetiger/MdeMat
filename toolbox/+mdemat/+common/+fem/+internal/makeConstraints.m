function constraints=makeConstraints(space,B,data,tolerance)
% Sparse incremental elimination of local trace rows, never dense nullspace.
if nargin<4,tolerance=1e-10;end
n=space.NGlobalDofs;B=sparse(B);
if size(B,2)~=n||size(B,1)~=size(data,1)||any(~isfinite(nonzeros(B)))||any(~isfinite(data(:)))
    error('mdemat:fem:Constraints','Constraint rows and values have invalid dimensions/data.');
end
R=sparse(0,n);D=zeros(0,size(data,2),'like',data);piv=zeros(1,0);
for k=1:size(B,1)
    row=B(k,:);rhs=data(k,:);scale=max(1,norm(row,Inf));
    for j=1:numel(piv)
        v=row(piv(j));if abs(v)>tolerance*scale,row=row-v*R(j,:);rhs=rhs-v*D(j,:);end
    end
    [~,jj,vv]=find(row);keep=abs(vv)>=tolerance*scale;
    row=sparse(ones(1,nnz(keep)),jj(keep),vv(keep),1,n);[mx,p]=max(abs(row));
    if mx<=tolerance*scale
        if norm(rhs,Inf)>tolerance*max(1,norm(data(k,:),Inf)),error('mdemat:fem:IncompatibleConstraints','Boundary/periodic rows are incompatible.');end
        continue
    end
    a=row(p);R(end+1,:)=row/a;D(end+1,:)=rhs/a;piv(end+1)=p;
end
free=setdiff(1:n,piv,'stable');P=sparse(free,1:numel(free),ones(size(free)),n,numel(free));lift=zeros(n,size(data,2),'like',data);
for j=numel(piv):-1:1
    r=R(j,:);r(piv(j))=0;
    P(piv(j),:)=-r*P;lift(piv(j),:)=D(j,:)-r*lift;
end
constraints=struct('Type',"mdemat.fem.constraints",'SpaceId',space.Identity,'NGlobalDofs',n, ...
    'Matrix',B,'Values',data,'P',P,'g0',lift,'Prolongation',P,'Lift',lift, ...
    'FreeDofs',free,'PivotDofs',piv,'Tolerance',tolerance);
end
