function [X, TF] = intersectSegmentPlane(X1, X2, a, b, options)
%INTERSECTSEGMENTPLANE Unique finite intersections with a'*x+b=0.
%   Columns pair segments and planes; either collection may have one member.
%   X packs the intersections selected by TF. A coplanar nonpoint segment
%   has no unique intersection. tol is a positive physical distance; its
%   default is local to each segment, independent of other batch members.
%   Products and endpoint distances use a shared binary scale, so finite
%   endpoints need not have a representable difference or plane residual.
%   Two single endpoint arrays retain single output and default precision;
%   intermediate plane arithmetic uses double precision.
arguments
    X1 {mustBeNumeric}
    X2 {mustBeNumeric}
    a {mustBeNumeric}
    b {mustBeNumeric}
    options.tol = []
end
identifier='mdemat:common:geometry:SegmentByPlaneIntersector:InvalidInput';
assert(isreal(X1) && isreal(X2) && all(isfinite(X1),'all') && all(isfinite(X2),'all'), ...
    identifier,'Endpoints must be finite and real.');
assert(isequal(size(X1),size(X2)),identifier,'Endpoint shapes must match.');
nd=size(X1,1);
assert(nd>=2,'mdemat:common:geometry:SegmentByPlaneIntersector:DimensionMismatch', ...
    'Segment coordinates require at least two rows.');
assert(isempty(options.tol) || (isnumeric(options.tol) && isreal(options.tol) && ...
    isscalar(options.tol) && isfinite(options.tol) && options.tol>0), ...
    identifier,'Tolerance must be a positive finite distance.');
assert(size(a,1)==nd,'mdemat:common:geometry:SegmentByPlaneIntersector:DimensionMismatch', ...
    'Plane dimension must match the segment dimension.');
assert(numel(a)==nd*numel(b) && isreal(a) && isreal(b) && ...
    all(isfinite(a),'all') && all(isfinite(b),'all'),identifier, ...
    'Supply finite real normal vectors and one offset per plane.');
coordinateClass='double';
if isa(X1,'single') && isa(X2,'single'), coordinateClass='single'; end
X1=reshape(double(X1),nd,[]); X2=reshape(double(X2),nd,[]);
a=reshape(double(a),nd,[]); b=reshape(double(b),1,[]);
assert(all(any(a~=0,1)),identifier,'Normal vectors must be nonzero.');
nL=size(X1,2); nP=size(a,2);
if nL==0 || nP==0, X=zeros(0,0,coordinateClass); TF=false(1,0); return; end
assert(nL==nP || nL==1 || nP==1,identifier,'Use paired counts or a single segment/plane.');
count=max(nL,nP); TF=false(1,count); intersections=zeros(nd,count,coordinateClass);
for column=1:count
    segment=min(column,nL); plane=min(column,nP);
    first=full(X1(:,segment)); last=full(X2(:,segment));
    tolerance=full(double(options.tol));
    if isempty(tolerance), tolerance=segmentTolerance(first,last,coordinateClass); end
    [startDistance,endDistance,scaledTolerance]=planeDistances( ...
        first,last,full(a(:,plane)),full(b(plane)),tolerance);
    difference=startDistance-endDistance;
    nearStart=abs(startDistance)<=scaledTolerance;
    nearEnd=abs(endDistance)<=scaledTolerance;
    parameter=startDistance/difference;
    if nearStart, parameter=0; end
    if nearEnd, parameter=1; end
    unique=abs(difference)>scaledTolerance && parameter>=0 && parameter<=1;
    point=norm(last-first)<=tolerance && nearStart;
    if unique || point
        if point, parameter=double(nearEnd); end
        intersections(:,column)=convexPoint(first,last,parameter);
        TF(column)=true;
    end
end
if any(TF), X=intersections(:,TF); else, X=zeros(0,0,coordinateClass); end
end

function tolerance=segmentTolerance(first,last,coordinateClass)
coordinates=max(abs([first;last]));
span=max(abs(last-first));
if span<=double(realmax(coordinateClass))
    spacing=double(eps(cast(span,coordinateClass)));
else
    % A finite pair can span more than realmax; its spacing is still finite.
    spacing=2*double(eps(cast(coordinates,coordinateClass)));
end
tolerance=32*spacing+8*double(eps(cast(coordinates,coordinateClass)));
end

function [firstDistance,lastDistance,tolerance]=planeDistances(first,last,normal,offset,tol)
% The equation is scaled before products, not after an overflowing dot.
% All normalized terms and the tolerance share 2^exponent equation units.
[mn,en]=log2(abs(normal));
[m1,e1]=log2(abs(first)); [m2,e2]=log2(abs(last));
[mb,eb]=log2(abs(offset));
e1=en+e1; e2=en+e2;
active1=normal~=0 & first~=0; active2=normal~=0 & last~=0;
exponents=[e1(active1);e2(active2)];
if offset~=0, exponents(end+1)=eb; end
if isempty(exponents)
    firstDistance=0; lastDistance=0; tolerance=1; return;
end
exponent=max(exponents);
terms1=zeros(size(normal)); terms2=terms1; constant=0;
terms1(active1)=sign(normal(active1)).*sign(first(active1)).* ...
    pow2(mn(active1).*m1(active1),e1(active1)-exponent);
terms2(active2)=sign(normal(active2)).*sign(last(active2)).* ...
    pow2(mn(active2).*m2(active2),e2(active2)-exponent);
if offset~=0, constant=sign(offset)*pow2(mb,eb-exponent); end
firstDistance=sum(terms1)+constant;
lastDistance=sum(terms2)+constant;
scale=max(abs(normal));
[ms,es]=log2(scale); [ml,el]=log2(norm(normal/scale));
[mt,et]=log2(tol);
tolerance=pow2(mt*ms*ml,et+es+el-exponent);
lost1=any(active1 & terms1==0); lost2=any(active2 & terms2==0);
guard1=8*numel(normal)*eps(sum(abs(terms1))+abs(constant));
guard2=8*numel(normal)*eps(sum(abs(terms2))+abs(constant));
if tolerance<numel(normal)*(realmin*eps) && ...
        ((lost1 && abs(firstDistance)<=guard1) || (lost2 && abs(lastDistance)<=guard2))
    error('mdemat:geometry:UnresolvedPlaneResidual', ...
        'Cancellation and product underflow prevent resolving this plane residual.');
end
end

function point=convexPoint(first,last,parameter)
% Opposite-sign endpoints use a convex sum, avoiding last-first overflow.
sameSign=sign(first)==sign(last);
point=(1-parameter)*first+parameter*last;
point(sameSign)=first(sameSign)+parameter*(last(sameSign)-first(sameSign));
assert(all(isfinite(point)),'mdemat:geometry:UnrepresentableIntersection', ...
    'The requested intersection is not a finite representable point.');
end
