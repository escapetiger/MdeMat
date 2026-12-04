function constraints=clampedConstraints(space,facets,g,h,options)
%CLAMPEDCONSTRAINTS Impose value and normal derivative traces, leaving free jets.
% G may be a smooth extension jet Value/Gradient/Hessian. Alternatively G/H
% are constants, or boundary jet records Value/TangentialDerivative/
% TangentialSecondDerivative (G) and Value/TangentialDerivative (H).
arguments
    space
    facets (1,:) double
    g = 0
    h = []
    options.tolerance (1,1) double {mustBePositive} = 1e-9
end
if ~ismember(space.Conformity,["H2","nonconformingH2"]),error('mdemat:fem:ConstraintConformity','Clamped constraints require a second-order conforming/nonconforming space.');end
mdemat.common.fem.internal.boundaryDofs(space,facets);f=space.Topology.Facets;d=space.NDims;
B=sparse(0,space.NGlobalDofs);data=[];family=lower(string(space.Element.Family));
traceOrder=2;if contains(family,"morley"),traceOrder=0;end
if d==2&&traceOrder==2&&isstruct(g)&&isfield(g,'Gradient')&&~isfield(g,'Hessian')
    error('mdemat:fem:BoundaryJet','This element requires an explicit extension Hessian.');
end
for fid=facets
    e=f.Cells(fid,1);lf=f.LocalFaces(fid,1);geom=space.cellGeometry(e);ent=geom.Entities{d}{lf};n=ent.Normal;
    if dot(n,mean(ent.Vertices,2)-mean(geom.Vertices,2))<0,n=-n;end
    ix=space.dofIndices(e);
    if d==1
        X=ent.Vertices;xi=geom.Jacobian\(X-geom.Origin);T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);
        [gv,~,~,hv]=traceData(g,h,X,n,[],0);append(T.Values(:,1,1).',gv);append(reshape(T.Gradients(:,1,1,1),1,[])*n,hv);continue
    end
    t=ent.TangentFrame(:,1);X=ent.Vertices(:,[1,end]);xi=geom.Jacobian\(X-geom.Origin);
    T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=2);family=lower(string(space.Element.Family));
    for a=1:2
        [gv,gt,gtt,hv,ht]=traceData(g,h,X(:,a),n,t,traceOrder);
        V=T.Values(:,1,a).';G=reshape(T.Gradients(:,1,:,a),space.NLocalDofs,d);H=reshape(T.Hessians(:,:,:,a),space.NLocalDofs,d*d);
        append(V,gv);
        if contains(family,"morley"),continue;end
        append((G*t).',gt);append((G*n).',hv);
        append((H*reshape(n*t.',[],1)).',ht);
        if contains(family,"bell")||contains(family,"argyris"),append((H*reshape(t*t.',[],1)).',gtt);end
    end
    if (contains(family,"morley")||contains(family,"argyris"))&&string(space.Element.DualVariant)=="edgeAverage"
        [xi,w,X,~,~]=mdemat.common.fem.entityRule(ent,2*space.Element.EmbeddedSuperdegree+2);
        T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);row=zeros(1,space.NLocalDofs);rhs=[];
        for q=1:numel(w)
            [~,~,~,hv]=traceData(g,h,X(:,q),n,t,0);
            row=row+(reshape(T.Gradients(:,1,:,q),space.NLocalDofs,d)*n).'*w(q);
            if isempty(rhs),rhs=zeros(size(hv),'like',hv);end;rhs=rhs+hv*w(q);
        end
        append(row/sum(w),rhs/sum(w));
    elseif contains(family,"argyris")||contains(family,"morley")
        X=mean(ent.Vertices,2);xi=geom.Jacobian\(X-geom.Origin);T=mdemat.common.fem.cellTabulation(space,xi,elements=e,derivativeOrder=1);
        [~,~,~,hv]=traceData(g,h,X,n,t,traceOrder);append((reshape(T.Gradients(:,1,:,1),space.NLocalDofs,d)*n).',hv);
    end
end
if isempty(data),data=zeros(0,1);end
constraints=mdemat.common.fem.internal.makeConstraints(space,B,data,options.tolerance);
    function append(row,rhs)
        if isempty(data)&&size(B,1)==0,data=zeros(0,numel(rhs),'like',rhs);end
        if size(data,2)~=numel(rhs),error('mdemat:fem:BoundaryJet','Boundary field counts differ.');end
        z=sparse(1,space.NGlobalDofs);z(ix)=row;B(end+1,:)=z;data(end+1,:)=reshape(rhs,1,[]);
    end
end
function [v,vt,vtt,hv,ht]=traceData(g,h,X,n,t,traceOrder)
d=size(X,1);v=read(g,'Value',X,1);nf=numel(v);vt=zeros(1,nf);vtt=vt;hv=vt;ht=vt;
if isstruct(g)&&isfield(g,'Gradient')
    G=read(g,'Gradient',X,d);G=reshape(G,d,nf);hv=n.'*G;
    if ~isempty(t),vt=t.'*G;end
    if ~isempty(t)&&traceOrder>0
        H=reshape(read(g,'Hessian',X,d*d),d,d,nf);
        for j=1:nf,vtt(j)=t.'*H(:,:,j)*t;ht(j)=n.'*H(:,:,j)*t;end
    end
elseif isa(g,'function_handle')||isstruct(g)
    if ~isempty(t)&&traceOrder>0
        vt=read(g,'TangentialDerivative',X,1);vtt=read(g,'TangentialSecondDerivative',X,1);
    end
end
if ~isempty(h)
    hv=read(h,'Value',X,1);ht=zeros(1,numel(hv),'like',hv);
    if ~isempty(t)&&traceOrder>0&&(isstruct(h)||isa(h,'function_handle')),ht=read(h,'TangentialDerivative',X,1);end
elseif ~(isnumeric(g)||isstruct(g)&&isfield(g,'Gradient'))
    error('mdemat:fem:BoundaryJet','Provide normal derivative data or a smooth extension jet.');
end
v=reshape(v,1,[]);vt=reshape(vt,1,[]);vtt=reshape(vtt,1,[]);hv=reshape(hv,1,[]);ht=reshape(ht,1,[]);
end
function v=read(s,name,X,n)
if isstruct(s)
    if ~isfield(s,name),error('mdemat:fem:BoundaryJet','Boundary jet lacks %s.',name);end
    s=s.(name);
elseif name~="Value"
    if isnumeric(s),v=zeros(n,1);return;else,error('mdemat:fem:BoundaryJet','Boundary derivatives must be supplied explicitly.');end
end
if isa(s,'function_handle'),v=s(reshape(X,size(X,1),1,1));else,v=s;end
if ~isnumeric(v)||any(~isfinite(v(:)))||mod(numel(v),n)~=0,error('mdemat:fem:BoundaryJet','Invalid boundary jet data.');end
v=reshape(v,n,[]);
end
