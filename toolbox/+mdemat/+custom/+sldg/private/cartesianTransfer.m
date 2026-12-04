function result=cartesianTransfer(space,bcType,velocity,tTo,tFrom)
%CARTESIANTRANSFER Conservative translation between nonuniform Grid cells.
% M_K T_KJ = integral_(K intersect (J+delta)) conj(phi_K(x))*phi_J(x-delta).
% Disjoint sorted axis partitions need a linear overlap sweep, rather than
% a general interval tree. Their Cartesian products are rectangles, so tensor
% Gauss rules integrate each smooth overlap without convex clipping/fans.
% Specular reflection uses mirror images and couples velocity columns in
% vec(U), U ng-by-nv. Geometry and physical duals always come from the actual
% Space/Element; no geometric or basis cache survives a call.
d=space.NDims;nl=space.NLocalDofs;ne=space.NMeshElements;ng=space.NGlobalDofs;
reflecting=string(bcType)=="reflecting";
if reflecting
    if ~ismatrix(velocity)||size(velocity,1)~=d||size(velocity,2)<1
        error('mdemat:sldg:ReflectionVelocityShape','Supply a d-by-nv mirror-closed velocity set.');
    end
    velocity=full(velocity);
    partners=mdemat.common.geometry.reflectionPartners(velocity);nv=size(velocity,2);
else
    if numel(velocity)~=d
        error('mdemat:fem:CharacteristicShape','Supply one constant velocity per physical dimension.');
    end
    velocity=reshape(velocity,d,1);partners=[];nv=1;
end
delta=velocity*(tTo-tFrom);joint=ng*nv;
if any(~isfinite(delta),'all')
    error('mdemat:sldg:Displacement','The characteristic displacement is outside the floating-point range.');
end
if all(delta==0,'all'),result=speye(joint);return;end
mesh=space.Mesh;box=reshape(mesh.BBox,2,[]);periods=diff(box,1,1).';
span=max(periods);coordinateScale=max([abs(box(:));span]);tol=128*eps(coordinateScale);
if ~(isfinite(span)&&span>0&&tol<span/1024)
    error('mdemat:sldg:GeometryResolution','Cell coordinates do not resolve a positive domain extent.');
end
periodic=string(bcType)=="periodic";
% Work relative to the domain origin. Adding a small overlap width to a
% large physical coordinate can destroy both constant preservation and
% higher-order moments. Affine Grids certify h independently of their rounded
% display vertices; retain that map when constructing the local partition.
if mesh.IsUniform
    affine=mesh.AffineAxes;axes=cell(1,d);
    for axis=1:d,axes{axis}=(0:affine(axis).Count)*affine(axis).Spacing;end
else
    axes=mesh.Vertices;
    for axis=1:d,axes{axis}=axes{axis}-axes{axis}(1);end
end
if reflecting
    % Even numbers of wall collisions preserve both position and velocity.
    % Reduction by L instead of 2L would lose the velocity-branch parity.
    periods=2*periods;
    if any(~isfinite(periods))
        error('mdemat:sldg:GeometryResolution','Reflected domain periods must be representable finite lengths.');
    end
    % REM retains opposite signs even for tiny +/- displacements; MOD of
    % a small negative value would subtract nearly equal 2L quantities.
    delta=rem(delta,periods);
    for axis=1:d
        positive=delta(axis,:)>periods(axis)/2;
        negative=delta(axis,:)<=-periods(axis)/2;
        delta(axis,positive)=delta(axis,positive)-periods(axis);
        delta(axis,negative)=delta(axis,negative)+periods(axis);
    end
    % The half-open range (-L,L] gives both +/-L the same representative.
    % They describe the identical wall-reflected position and velocity map.
    if all(delta==0,'all'),result=speye(joint);return;end
elseif periodic
    % A Grid is itself a Cartesian partition of its box, with opposing
    % index facets paired. No global facet topology is needed to prove this.
    delta=mod(delta,periods);
    positive=delta>periods/2;delta(positive)=delta(positive)-periods(positive);
    if all(delta==0),result=speye(ng);return;end
elseif any(abs(delta)>=periods)
    result=sparse(ng,ng);return
end
overlaps=cell(nv,d);
for v=1:nv
    for axis=1:d
        overlaps{v,axis}=axisOverlaps(axes{axis},delta(axis,v),periodic,reflecting);
    end
end

% A scalar tensor polynomial of superdegree p has degree at most 2p per
% coordinate in a product of two bases, including a physical-dual transform.
[nodes,weights]=mdemat.common.fem.referenceRule(space.Element.CellType,2*space.Element.EmbeddedSuperdegree);
referenceBox=reshape(space.Element.Geometry.BBox,2,[]);
referenceWidths=diff(referenceBox,1,1).';
referenceCenter=referenceBox(1,:).'+referenceWidths/2;
massNodes=referenceBox(1,:).'+(nodes+.5).*referenceWidths;
massWeights=weights*prod(referenceWidths);
budget=128*1024^2;
localBytes=64*(d+1)^2*nl*numel(weights)+64*nl^2;
if ~isfinite(localBytes)||localBytes+64>budget
    error('mdemat:sldg:MemoryBudget','The local characteristic integration workspace exceeds 128 MiB.');
end
buffer=mdemat.common.fem.internal.cooBuffer(joint,joint,budget-localBytes,min(ne*nl^2*2^d*nv,2^24));
% Per-call geometry is shared by target and upstream tables. Do not cache
% physical basis values or masses across calls: derived element stages may
% depend on cell geometry and mutable algorithm parameters.
cells=cell(1,ne);
for cellId=1:ne,cells{cellId}=space.cellGeometry(cellId);end
resolution=mesh.Resolution;strides=[1,cumprod(resolution(1:end-1))];
for k=1:ne
    multi=mod(floor((k-1)./strides),resolution)+1;
    geometry=cells{k};ids=space.dofIndices(k);R=[];
    for targetVelocity=1:nv
        starts=zeros(d,1);counts=zeros(d,1);
        for axis=1:d
            index=overlaps{targetVelocity,axis}.Offsets;starts(axis)=index(multi(axis));
            counts(axis)=index(multi(axis)+1)-starts(axis);
        end
        if any(counts==0),continue;end
        if isempty(R)
            % One physical cell mass serves every velocity branch. Recipe
            % duals may depend on this cell's actual geometry and units.
            table=space.Element.tabulateCell(geometry,massNodes,0);
            V=reshape(table.Values,nl,[]);
            mass=(conj(V).*(massWeights*abs(geometry.Determinant)))*V.';
            [R,flag]=chol((mass+mass')/2);
            if flag~=0,error('mdemat:sldg:MassRank','The physical scalar cell mass must be positive definite.');end
        end
        rows=ids+(targetVelocity-1)*ng;
        piece=0;nPieces=prod(counts);pieceStrides=[1;cumprod(counts(1:end-1))];
        while piece<nPieces
            records=starts+mod(floor(piece./pieceStrides),counts);
            lower=zeros(d,1);upper=lower;shift=lower;source=lower;orientation=ones(d,1);
            sourceVelocity=targetVelocity;
            for axis=1:d
                entry=overlaps{targetVelocity,axis};index=records(axis);
                lower(axis)=entry.Lower(index);upper(axis)=entry.Upper(index);
                shift(axis)=entry.Shift(index);source(axis)=entry.Source(index);
                orientation(axis)=entry.Orientation(index);
                if orientation(axis)<0,sourceVelocity=partners(sourceVelocity,axis);end
            end
            j=1+strides*(source-1);sourceGeometry=cells{j};widths=upper-lower;
            X=lower+(nodes+.5).*widths;W=weights*prod(widths);
            targetCenter=zeros(d,1);sourceCenter=targetCenter;
            for axis=1:d
                coordinates=axes{axis};targetIndex=multi(axis);sourceIndex=source(axis);
                targetCenter(axis)=coordinates(targetIndex)+(coordinates(targetIndex+1)-coordinates(targetIndex))/2;
                sourceCenter(axis)=coordinates(sourceIndex)+(coordinates(sourceIndex+1)-coordinates(sourceIndex))/2;
            end
            targetXi=referenceCenter+geometry.Jacobian\(X-targetCenter);
            sourceXi=referenceCenter+sourceGeometry.Jacobian\(orientation.*(X-shift)-sourceCenter);
            targetTable=space.Element.tabulateCell(geometry,targetXi,0);
            sourceTable=space.Element.tabulateCell(sourceGeometry,sourceXi,0);
            V=reshape(targetTable.Values,nl,[]);U=reshape(sourceTable.Values,nl,[]);
            moments=(conj(V).*W)*U.';local=R\(R'\moments);
            columns=space.dofIndices(j)+(sourceVelocity-1)*ng;
            buffer=mdemat.common.fem.internal.cooAppend(buffer,rows,columns,local);
            piece=piece+1;
        end
    end
end
result=mdemat.common.fem.internal.cooFinish(buffer);
end

function result=axisOverlaps(nodes,delta,periodic,reflecting)
% CSR adjacency: each target interval owns positive-length source overlaps.
% Each ordered sweep visits at most 2n-1 overlaps. Periodic mode uses normal
% source order and adjacent period images; specular mode combines normal
% and reversed source order, retaining each record's source orientation.
n=numel(nodes)-1;periodLength=nodes(end)-nodes(1);translations=delta;orientations=1;
if periodic
    translations=delta+(-1:1)*periodLength;orientations=ones(1,3);
elseif reflecting&&delta~=0
    % For delta in [-L,L], the original partition and one reflected copy
    % exactly cover the target domain. No per-collision tracing is needed.
    mirrored=delta;if delta<0,mirrored=2*periodLength+delta;end
    translations=[delta,mirrored];orientations=[1,-1];
end
capacity=2*n*numel(translations);target=zeros(1,capacity);source=target;
lower=target;upper=target;shift=target;orientation=target;used=0;
for image=1:numel(translations)
    translation=translations(image);orientationSign=orientations(image);i=1;j=1;
    while i<=n&&j<=n
        a=nodes(i);b=nodes(i+1);sourceIndex=j;
        if orientationSign>0
            c=nodes(j)+translation;e=nodes(j+1)+translation;
        else
            sourceIndex=n+1-j;c=translation-nodes(sourceIndex+1);e=translation-nodes(sourceIndex);
        end
        left=max(a,c);right=min(b,e);
        if right>left
            used=used+1;target(used)=i;source(used)=sourceIndex;
            lower(used)=left;upper(used)=right;shift(used)=translation;
            orientation(used)=orientationSign;
        end
        if b<e,i=i+1;elseif e<b,j=j+1;else,i=i+1;j=j+1;end
    end
end
counts=accumarray(target(1:used).',1,[n,1]);offsets=[1;1+cumsum(counts)];
% Bucket by target in linear time; avoid a sort and per-overlap cell growth.
order=zeros(1,used);cursor=offsets(1:end-1);
for k=1:used
    index=target(k);order(cursor(index))=k;cursor(index)=cursor(index)+1;
end
result=struct('Offsets',offsets,'Source',source(order),'Lower',lower(order), ...
    'Upper',upper(order),'Shift',shift(order),'Orientation',orientation(order));
end
