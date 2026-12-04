function result=polytopeTransfer(space,bcType,velocity,tTo,tFrom,boundary)
%POLYTOPETRANSFER Conservative affine-cell characteristic projection.
% M_K T_KJ = integral_(K intersect (J+delta)) conj(phi_K(x))*phi_J(x-delta).
% Convex pieces are triangulated and integrated at an exact polynomial order;
% this is a weak overlap transfer, rather than departure-point interpolation.
d=space.NDims;nl=space.NLocalDofs;ne=space.NMeshElements;ng=space.NGlobalDofs;
if numel(velocity)~=d
    error('mdemat:fem:CharacteristicShape','Supply one constant velocity per physical dimension.');
end
delta=reshape(velocity,d,1)*(tTo-tFrom);isLoad=~isempty(boundary);
if any(~isfinite(delta))
    error('mdemat:sldg:Displacement','The characteristic displacement is outside the floating-point range.');
end
if all(delta==0)
    if isLoad,result=sparse(ng,1);else,result=speye(ng);end
    return
end
if isLoad&&string(bcType)=="periodic",result=sparse(ng,1);return;end
box=reshape(space.Mesh.BBox,2,[]);periods=diff(box,1,1).';
span=max(periods);coordinateScale=max([abs(box(:));span]);tol=128*eps(coordinateScale);
if ~(isfinite(span)&&span>0&&tol<span/1024)
    error('mdemat:sldg:GeometryResolution','Cell coordinates do not resolve a positive domain extent.');
end
cells=cell(1,ne);lower=zeros(d,ne);upper=lower;
for e=1:ne
    geometry=space.cellGeometry(e);[A,b]=cellPlanes(geometry);
    cells{e}=struct('Geometry',geometry,'A',A,'b',b);
    lower(:,e)=min(geometry.Vertices,[],2);upper(:,e)=max(geometry.Vertices,[],2);
end
periodic=string(bcType)=="periodic";
if periodic
    % Pairing is a mathematical input, not an inferred boundary convention.
    mdemat.custom.dg.internal.recipePeriodicPartners(space,bcType);
    validateBoxBoundary(space,cells,box,tol);
    delta=mod(delta,periods);
    positive=delta>periods/2;delta(positive)=delta(positive)-periods(positive);
    images=periodicImages(periods);
else
    images=zeros(d,1);
end
% A tensor Qp restricted to a clipping simplex has total degree at most dp;
% a simplex Pp already declares total degree p.
totalDegree=space.Element.EmbeddedSuperdegree;
if isa(space.Element.Geometry,'mdemat.data.geometry.Orthotope'),totalDegree=d*totalDegree;end
degree=2*totalDegree+2;
[massNodes,massWeights]=mdemat.common.fem.referenceRule(space.Element.CellType,degree);
simplexTypes=["interval","triangle","tetrahedron"];
[simplexNodes,simplexWeights]=mdemat.common.fem.referenceRule(simplexTypes(d),degree);
if d==1
    % The public interval rule uses [-1/2,1/2], whereas each clipping
    % segment is mapped as v0+(v1-v0)*s with 0 <= s <= 1.
    bounds=space.Element.Geometry.BBox;
    massNodes=(massNodes+0.5)*(bounds(2)-bounds(1))+bounds(1);
    massWeights=massWeights*(bounds(2)-bounds(1));
    simplexNodes=simplexNodes+0.5;
end
localBytes=64*(d+1)^2*nl*max(numel(massWeights),numel(simplexWeights))+64*nl^2;
budget=128*1024^2;
if ~isfinite(localBytes)||localBytes+64>budget
    error('mdemat:sldg:MemoryBudget','The local characteristic integration workspace exceeds 128 MiB.');
end
% Bound basis tables even when a clipped polytope produces many integration
% simplexes. This is a numerical workspace estimate, not an allocator/process
% peak-memory guarantee; the final sparse matrix is separate storage.
maxPoints=max(1,floor((budget-64*nl^2)/(64*(d+1)^2*nl)));
if isLoad
    [domainA,domainB]=convexDomain(space,cells,tol);
    rates=-domainA*delta;active=find(rates>tol);
    result=zeros(ng,1);
else
    expected=min(ne*nl^2*16,2^24);
    buffer=mdemat.common.fem.internal.cooBuffer(ng,ng,budget-localBytes,expected);
end
for k=1:ne
    target=cells{k};geometry=target.Geometry;ids=space.dofIndices(k);
    table=space.Element.tabulateCell(geometry,massNodes,0);
    values=reshape(table.Values,nl,[]);
    mass=(conj(values).*(massWeights*abs(geometry.Determinant)))*values.';
    [R,flag]=chol((mass+mass')/2);
    if flag~=0,error('mdemat:sldg:MassRank','The physical scalar cell mass must be positive definite.');end
    if isLoad
        load=zeros(nl,1,'like',values);
        for i=reshape(active,1,[])
            % x-s*delta first exits through i. Among active faces, minimize
            % s_i=(b_i-n_i*x)/(-n_i*delta), with 0 <= s_i <= 1.
            n=domainA(i,:);q=rates(i);others=active(active~=i);
            A=[target.A;-n];b=[target.b;-domainB(i)-n*delta];
            if ~isempty(others)
                A=[A;q*domainA(others,:)-rates(others)*n]; %#ok<AGROW>
                b=[b;q*domainB(others)-rates(others)*domainB(i)]; %#ok<AGROW>
            end
            [X,W]=regionRule(A,b,geometry.Vertices,tol,simplexNodes,simplexWeights);
            if isempty(W),continue;end
            for first=1:maxPoints:numel(W)
                points=first:min(first+maxPoints-1,numel(W));coordinates=X(:,points);
                fraction=(domainB(i)-n*coordinates)/q;
                fraction=min(1,max(0,fraction));
                inflow=coordinates-delta.*fraction;times=tTo-(tTo-tFrom)*fraction;
                prescribed=boundary(inflow,t=times);
                if ~isnumeric(prescribed)||any(~isfinite(prescribed),'all')|| ...
                        (~isscalar(prescribed)&&numel(prescribed)~=numel(points))
                    error('mdemat:sldg:BoundaryShape','Prescribe one finite scalar inflow value per characteristic.');
                end
                if isscalar(prescribed),prescribed=repmat(prescribed,1,numel(points));end
                V=physicalValues(space,geometry,coordinates,nl);
                load=load+(conj(V).*W(points))*reshape(prescribed,[],1);
            end
        end
        result(ids)=R\(R'\load);
    else
        % Bounding boxes cheaply exclude cells before polytope intersection.
        for image=1:size(images,2)
            shift=delta+images(:,image);
            candidate=find(all(upper+shift>=lower(:,k)-tol,1)&all(lower+shift<=upper(:,k)+tol,1));
            for j=reshape(candidate,1,[])
                source=cells{j};A=[target.A;source.A];b=[target.b;source.b+source.A*shift];
                [X,W]=regionRule(A,b,geometry.Vertices,tol,simplexNodes,simplexWeights);
                if isempty(W),continue;end
                moments=zeros(nl,nl);
                for first=1:maxPoints:numel(W)
                    points=first:min(first+maxPoints-1,numel(W));coordinates=X(:,points);
                    V=physicalValues(space,geometry,coordinates,nl);
                    U=physicalValues(space,source.Geometry,coordinates-shift,nl);
                    moments=moments+(conj(V).*W(points))*U.';
                end
                local=R\(R'\moments);
                buffer=mdemat.common.fem.internal.cooAppend(buffer,ids,space.dofIndices(j),local);
            end
        end
    end
end
if ~isLoad,result=mdemat.common.fem.internal.cooFinish(buffer);end
end

function values=physicalValues(space,geometry,X,nl)
xi=geometry.Jacobian\(X-geometry.Origin);
table=space.Element.tabulateCell(geometry,xi,0);
values=reshape(table.Values,nl,[]);
end

function [A,b]=cellPlanes(geometry)
d=size(geometry.Vertices,1);facets=geometry.Entities{d};A=zeros(numel(facets),d);b=zeros(numel(facets),1);
for i=1:numel(facets)
    f=facets{i};normal=f.OutwardNormal(:);normal=normal/norm(normal);
    A(i,:)=normal.';b(i)=normal.'*f.Vertices(:,1);
end
end

function [A,b]=convexDomain(space,cells,tol)
% Reject nonconvex inflow domains instead of replacing their physical wall
% by the bounding box. Upwind DG remains available on such meshes.
d=space.NDims;topology=space.Topology;boundary=topology.Facets.IsBoundary;
A=zeros(0,d);b=zeros(0,1);
for k=1:space.NMeshElements
    ids=topology.CellEntities{d}(k,:);selected=find(boundary(ids));
    for face=reshape(selected,1,[])
        n=cells{k}.A(face,:);offset=cells{k}.b(face);
        match=all(abs(A-n)<=256*eps,2)&abs(b-offset)<=tol;
        if ~any(match),A(end+1,:)=n;b(end+1,1)=offset;end %#ok<AGROW>
    end
end
vertices=topology.Vertices;
for i=1:size(A,1)
    if any(A(i,:)*vertices-b(i)>tol)
        error('mdemat:sldg:NonconvexInflowDomain', ...
            'Characteristic inflow currently requires a convex domain; use upwind DG for nonconvex domains.');
    end
end
end

function validateBoxBoundary(space,cells,box,tol)
d=space.NDims;topology=space.Topology;boundary=topology.Facets.IsBoundary;
for k=1:space.NMeshElements
    ids=topology.CellEntities{d}(k,:);selected=find(boundary(ids));
    for face=reshape(selected,1,[])
        normal=cells{k}.A(face,:);[value,axis]=max(abs(normal));
        if abs(value-1)>256*eps||sum(abs(normal)>256*eps)~=1
            error('mdemat:sldg:PeriodicDomain','Periodic polytope transport requires an axis-aligned box.');
        end
        edge=box(1+(normal(axis)>0),axis);
        if abs(cells{k}.b(face)-normal(axis)*edge)>tol
            error('mdemat:sldg:PeriodicDomain','Every periodic boundary facet must lie on the box boundary.');
        end
    end
end
end

function shifts=periodicImages(periods)
d=numel(periods);n=3^d;shifts=zeros(d,n);
for axis=1:d
    ids=mod(floor((0:n-1)/3^(axis-1)),3)-1;
    shifts(axis,:)=periods(axis)*ids;
end
end

function [X,W]=regionRule(A,b,cellVertices,tol,xi,w)
% Enumerate independent supporting-plane intersections in local coordinates.
% All clipping is geometric; quadrature never crosses an upstream DG jump.
d=size(A,2);center=mean(cellVertices,2);b=b-A*center;
scale=max(abs(A),[],2);nonzero=scale>0;divisor=scale;divisor(~nonzero)=1;
norms=scale.*sqrt(sum((A./divisor).^2,2));keep=norms>0;
if any(~keep&b<0),X=zeros(d,0);W=zeros(1,0);return;end
A=A(keep,:)./norms(keep);b=b(keep)./norms(keep);
m=size(A,1);
if m<d||m>200||prod((m-d+1):m)/factorial(d)>2e5
    error('mdemat:sldg:ClippingBudget','The explicit convex clipping budget is exceeded.');
end
combinations=nchoosek(1:m,d);points=zeros(d,size(combinations,1));count=0;
for row=1:size(combinations,1)
    ids=combinations(row,:);equations=A(ids,:);
    if rcond(equations)<=eps,continue;end
    point=equations\b(ids);
    if any(A*point-b>tol),continue;end
    if count>0&&any(max(abs(points(:,1:count)-point),[],1)<=tol),continue;end
    count=count+1;points(:,count)=point;
end
points=points(:,1:count);
if count<d+1,X=zeros(d,0);W=zeros(1,0);return;end
if rank(points-points(:,1))<d,X=zeros(d,0);W=zeros(1,0);return;end
if d==1
    ends=[min(points),max(points)];pieces=reshape(ends,1,2,1);
elseif d==2
    indices=convhull(points(1,:),points(2,:));indices=indices(1:end-1);
    pieces=zeros(2,3,max(0,numel(indices)-2));
    for k=1:size(pieces,3),pieces(:,:,k)=points(:,indices([1,k+1,k+2]));end
else
    % Qhull triangulates each convex hull face. Connecting each face to an
    % interior centroid partitions the polyhedron into nonoverlapping tetrahedra.
    faces=convhulln(points.');middle=mean(points,2);pieces=zeros(3,4,size(faces,1));
    for k=1:size(faces,1),pieces(:,:,k)=[middle,points(:,faces(k,:))];end
end
nq=numel(w);X=zeros(d,nq*size(pieces,3));W=zeros(1,nq*size(pieces,3));used=0;
for k=1:size(pieces,3)
    vertices=pieces(:,:,k);J=vertices(:,2:end)-vertices(:,1);measure=abs(det(J));
    if measure==0,continue;end
    ids=used+(1:nq);X(:,ids)=vertices(:,1)+J*xi+center;W(ids)=measure*w;used=used+nq;
end
X=X(:,1:used);W=W(1:used);
end
