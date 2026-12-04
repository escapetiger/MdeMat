function [values,location]=evaluateAtPoints(space,c,X,options)
%EVALUATEATPOINTS Evaluate a global field at arbitrary affine physical points.
% Y is nv-by-nSamples-by-nFields. trace="error" (default) rejects multiple
% cell incidences; "first" selects the lowest cell ID; "all" preserves every
% trace, with LOCATION mapping each output column to the original point/cell.
% Outside points error by default. outside="nan" inserts one NaN sample and
% Cells=0 placeholder per outside point, never passed to an element evaluator.
% No discontinuous traces are averaged. All real-cell evaluations go through
% evaluateField physical mode, including centered interval Element domains.
% Tolerance broadens locator candidates only; the physical evaluator's closed
% domain and scale-aware map roundoff still apply. It does not extrapolate.
arguments
    space (1,1) mdemat.common.fem.Space
    c {mustBeFloat,mustBeFinite}
    X double {mustBeReal,mustBeFinite}
    options.trace (1,1) string {mustBeMember(options.trace,["error","first","all"])} = "error"
    options.outside (1,1) string {mustBeMember(options.outside,["error","nan"])} = "error"
    options.tolerance (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.batchSize (1,1) double {mustBeInteger,mustBePositive,mustBeFinite} = 1024
    options.maxBytes (1,1) double {mustBePositive,mustBeFinite} = 128*1024^2
end
if ~ismatrix(c)||size(c,1)~=space.NGlobalDofs
    error('mdemat:fem:CoefficientShape','Coefficients require ng-by-nFields canonical rows.');
end
d=space.NDims;
lookup=mdemat.common.geometry.locatePoints(space.Mesh,X,tolerance=options.tolerance,batchSize=options.batchSize,maxBytes=options.maxBytes/2);
% A positive geometric search tolerance must not silently extend a field's
% domain. Keep only incidences accepted by the physical evaluator itself.
keep=true(1,numel(lookup.Cells));
filterBatch=min(options.batchSize,max(1,floor(options.maxBytes/(1024*d))));
for cellId=unique(lookup.Cells)
    positions=find(lookup.Cells==cellId);g=space.cellGeometry(cellId);
    for start=1:filterBatch:numel(positions)
        ix=positions(start:min(numel(positions),start+filterBatch-1));
        physical=X(:,lookup.PointIndices(ix));xi=g.Jacobian\(physical-g.Origin);
        keep(ix)=~mdemat.common.fem.internal.referenceOutside(space,xi,g,physical);
    end
end
lookup.PointIndices=lookup.PointIndices(keep);lookup.Cells=lookup.Cells(keep);
lookup.ReferenceCoordinates=lookup.ReferenceCoordinates(:,keep);
if ~isempty(lookup.PointIndices)
    counts=accumarray(lookup.PointIndices(:),ones(numel(lookup.PointIndices),1),[lookup.PointCount,1]).';
else
    counts=zeros(1,lookup.PointCount);
end
lookup.Offsets=[1,1+cumsum(counts)];lookup.Outside=counts==0;
counts=diff(lookup.Offsets);np=lookup.PointCount;d=space.NDims;nv=space.Element.ValueShape;nf=size(c,2);
if any(lookup.Outside)&&options.outside=="error",error('mdemat:fem:OutsideMesh','A query point lies outside every mesh cell.');end
if options.trace=="error"&&any(counts>1),error('mdemat:fem:AmbiguousTrace','A point has multiple cell traces; select trace="first" or trace="all" explicitly.');end
if options.trace=="all",outputCounts=max(1,counts);else,outputCounts=ones(1,np);end
nout=sum(outputCounts);
if 16*nout*(nv*nf+d+4)>options.maxBytes/2,error('mdemat:fem:PointEvaluationBudget','All value/trace outputs exceed maxBytes; reduce the query batch.');end
pointIds=zeros(1,nout);cells=zeros(1,nout);reference=nan(d,nout);offsets=[1,1+cumsum(outputCounts)];
for p=1:np
    out=offsets(p):offsets(p+1)-1;pointIds(out)=p;
    if counts(p)==0,continue;end
    incident=lookup.Offsets(p):lookup.Offsets(p+1)-1;
    if options.trace~="all",incident=incident(1);end
    cells(out)=lookup.Cells(incident);reference(:,out)=lookup.ReferenceCoordinates(:,incident);
end
values=nan(nv,nout,nf,'like',full(c([])));
perPoint=16*(space.NLocalDofs*nv*(d*d+d+1)+nv*nf+3*d+8);
if perPoint>options.maxBytes/4,error('mdemat:fem:PointEvaluationBudget','A single physical basis sample exceeds maxBytes.');end
batch=min(options.batchSize,max(1,floor(options.maxBytes/(4*perPoint))));
for cellId=unique(cells(cells>0))
    positions=find(cells==cellId);
    for start=1:batch:numel(positions)
        ix=positions(start:min(numel(positions),start+batch-1));
        v=mdemat.common.fem.evaluateField(space,c,X(:,pointIds(ix)),elements=cellId,coordinateSystem="physical",outside="error");
        values(:,ix,:)=reshape(v,nv,numel(ix),nf);
    end
end
location=struct('PointIndices',pointIds,'Cells',cells,'ReferenceCoordinates',reference, ...
    'Offsets',offsets,'Outside',lookup.Outside,'ReferenceConvention',lookup.ReferenceConvention, ...
    'Coordinates',X(:,pointIds),'PointCount',np,'Trace',options.trace,'SpaceId',space.Identity, ...
    'ValueShape',nv,'FieldCount',nf);
end
