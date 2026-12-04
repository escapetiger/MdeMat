function constraints=periodicConstraints(space,pairs,options)
%PERIODICCONSTRAINTS Explicit translated facet pairs, including moment directions.
% PAIRS is 2-by-nPairs [slave;master] facet IDs, or a record with FacetPairs.
% A record with DofPairs instead identifies canonical duals explicitly.
arguments
    space
    pairs
    options.tolerance (1,1) double {mustBePositive} = 1e-10
end
n=space.NGlobalDofs;
if isstruct(pairs)&&isfield(pairs,'DofPairs')
    p=pairs.DofPairs;
    if size(p,1)~=2||any(~isfinite(p(:)))||any(p(:)~=fix(p(:)))||any(p(:)<1|p(:)>n),error('mdemat:fem:PeriodicPairs','Invalid canonical DoF pairs.');end
    m=size(p,2);B=sparse([1:m,1:m],[p(1,:),p(2,:)],[ones(1,m),-ones(1,m)],m,n);
else
    if isstruct(pairs),p=pairs.FacetPairs;else,p=pairs;end
    if size(p,1)~=2,error('mdemat:fem:PeriodicPairs','Facet pairs must be 2-by-nPairs.');end
    mdemat.common.fem.internal.boundaryDofs(space,p(:).');B=sparse(0,n);f=space.Topology.Facets;
    for k=1:size(p,2)
        es=f.Cells(p(1,k),1);em=f.Cells(p(2,k),1);gs=space.cellGeometry(es);gm=space.cellGeometry(em);
        fs=gs.Entities{space.NDims}{f.LocalFaces(p(1,k),1)};fm=gm.Entities{space.NDims}{f.LocalFaces(p(2,k),1)};
        delta=mean(fs.Vertices,2)-mean(fm.Vertices,2);
        dist=zeros(size(fs.Vertices,2),size(fm.Vertices,2));
        for a=1:size(dist,1),for b=1:size(dist,2),dist(a,b)=norm(fs.Vertices(:,a)-fm.Vertices(:,b)-delta);end;end
        if size(dist,1)~=size(dist,2)||any(min(dist,[],2)>options.tolerance*max(1,norm(fs.Vertices,'fro')))
            error('mdemat:fem:PeriodicPairs','Only matching translation periodic facets are supported.');
        end
        jet=struct('Value',@(X) basis(X,"value"),'Gradient',@(X) basis(X,"gradient"),'Hessian',@(X) basis(X,"hessian"));
        [~,cells,local]=mdemat.common.fem.internal.boundaryDofs(space,p(1,k));local=local(cells==es);
        D=space.Element.applyDofs(gs,jet,dofs=local);
        is=space.dofIndices(es);im=space.dofIndices(em);rows=sparse(numel(local),n);
        for j=1:numel(local),rows(j,is(local(j)))=1;rows(j,im)=rows(j,im)-D(j,:);end
        B=[B;rows];
    end
end
constraints=mdemat.common.fem.internal.makeConstraints(space,B,zeros(size(B,1),1),options.tolerance);
    function V=basis(X,kind)
        xi=gm.Jacobian\(reshape(X,space.NDims,[])-delta-gm.Origin);nq=size(xi,2);
        T=mdemat.common.fem.cellTabulation(space,xi,elements=em,derivativeOrder=2);
        switch kind
            case "value",V=permute(reshape(T.Values,space.NLocalDofs,space.Element.ValueShape,nq,1),[2,3,4,1]);
            case "gradient",V=permute(reshape(T.Gradients,space.NLocalDofs,space.Element.ValueShape,space.NDims,nq,1),[2,3,4,5,1]);
            case "hessian",V=permute(reshape(T.Hessians,space.NLocalDofs,1,space.NDims,space.NDims,nq,1),[2,3,4,5,6,1]);
        end
    end
end
