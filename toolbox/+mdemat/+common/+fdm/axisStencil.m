function stencil = axisStencil(x,m,options)
%AXISSTENCIL Local differentiation at the physical samples of one axis.
%   Periodic coordinates are translated by PERIOD before weights are formed.
%   Ghost sources are explicit external coordinates. Widths count distinct
%   samples; a request wider than the available axis is rejected.
arguments
    x (:,1) double {mustBeReal,mustBeFinite}
    m (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeNonnegative}
    options.width (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = 3
    options.boundaryWidth (1,:) double {mustBeReal,mustBeFinite,mustBeInteger,mustBePositive} = []
    options.side (1,1) string {mustBeMember(options.side,["centered","forward","backward"])} = "centered"
    options.closure (1,1) string {mustBeMember(options.closure,["onesided","periodic","ghost"])} = "onesided"
    options.period (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative} = 0
    options.ghostNodes (:,1) double {mustBeReal,mustBeFinite} = zeros(0,1)
    options.uniform (1,1) logical = false
    options.maxBytes (1,1) double {mustBePositive} = 256*1024^2
end
n=numel(x); width=options.width; boundaryWidth=options.boundaryWidth;
if isempty(boundaryWidth),boundaryWidth=width;end
if ~isscalar(boundaryWidth),error('mdemat:fdm:StencilWidth','boundaryWidth must be scalar.');end
if n==0 || any(diff(x)<=0) || m>=min(width,boundaryWidth)
    error('mdemat:fdm:InvalidStencil','Need increasing nodes and widths greater than the derivative order.');
end
periodic=options.closure=="periodic";
if periodic && (options.period<=0 || n<2 || x(end)-x(1)>=options.period || ~isempty(options.ghostNodes))
    error('mdemat:fdm:InvalidPeriod','A periodic axis requires distinct samples inside one positive period.');
end
if options.closure~="ghost" && ~isempty(options.ghostNodes)
    error('mdemat:fdm:GhostNodes','Ghost coordinates require closure="ghost".');
end
source=sort([x;options.ghostNodes]); ns=numel(source);
if any(diff(source)<=0) || any(options.ghostNodes>=x(1) & options.ghostNodes<=x(end))
    error('mdemat:fdm:GhostNodes','Ghost samples must be distinct and outside the real sample interval.');
end
available=ns; if periodic,available=n;end
if max(width,boundaryWidth)>available
    error('mdemat:fdm:StencilWidth','Requested stencil exceeds the number of distinct source samples.');
end
fdmBudget(8*(3*n*max(width,boundaryWidth)+8*n+ns),options.maxBytes);
[~,physicalRows]=ismember(x,source);
rowIds=cell(n,1); rowWeights=cell(n,1); certificate=cell(n,1); interior=false(n,1);
for row=1:n
    center=physicalRows(row); start=windowStart(center,width,options.side);
    count=width;
    if ~periodic && (start<1 || start+count-1>ns)
        count=boundaryWidth; start=windowStart(center,count,options.side);
    end
    if periodic
        ids=start+(0:count-1); turns=floor((ids-1)/n);
        wrapped=mod(ids-1,n)+1;
        % wrapped is returned as a row; keep physical coordinates a column.
        nodes=x(wrapped(:))+turns(:)*options.period; ids=wrapped;
    else
        start=max(1,min(ns-count+1,start)); ids=start+(0:count-1);nodes=source(ids);
    end
    [w,cert]=mdemat.common.fdm.weights(x(row),nodes(:),m,maxBytes=options.maxBytes);
    rowIds{row}=ids(:);rowWeights{row}=w;certificate{row}=cert;
    interior(row)=count==width && start==windowStart(center,width,options.side) && ...
        start>=1 && start+count-1<=ns;
end
% A declared affine grid permits one shared interior formula. Verify the
% actual rounded weights agree to roundoff before using this representation.
shared=find(interior); storage="indexed";
if options.uniform && ~isempty(shared) && options.closure~="ghost"
    first=shared(1); offsets=rowIds{first}-first; common=rowWeights{first};
    usable=true;
    for row=shared(:).'
        usable=usable && isequal(rowIds{row}-row,offsets) && ...
            norm(rowWeights{row}-common,Inf)<=256*eps*max(1,norm(common,Inf));
    end
    if usable
        boundary=find(~interior); storage="uniform";
        kernel=struct('InteriorRows',shared,'Offsets',offsets,'Weights',common, ...
            'Boundary',pack(boundary,rowIds,rowWeights),'BoundaryRows',boundary);
    end
end
if storage=="indexed",kernel=pack((1:n).',rowIds,rowWeights);end
maxMoment=max(cellfun(@(c) max(c.MomentResiduals,[],'all'),certificate));
stencil=struct('Version',1,'SourceSize',ns,'TargetSize',n,'DerivativeOrder',m, ...
    'Storage',storage,'Kernel',kernel,'Certificate',struct('PolynomialDegree',min(width,boundaryWidth)-1, ...
    'MaximumMomentResidual',maxMoment, ...
    'MaximumScaledWeightNorm1',max(cellfun(@(c)c.ScaledWeightNorm1,certificate)), ...
    'MinimumSeparation',min(cellfun(@(c)c.MinimumSeparation,certificate))));
end
function start=windowStart(center,width,side)
switch side
    case "forward",start=center;
    case "backward",start=center-width+1;
    otherwise,start=center-floor((width-1)/2);
end
end
function kernel=pack(rows,ids,weights)
lengths=cellfun(@numel,ids(rows));offsets=[1;1+cumsum(lengths)];
if isempty(rows),columns=zeros(0,1);values=zeros(0,1);
else,columns=vertcat(ids{rows});values=vertcat(weights{rows});end
kernel=struct('RowOffsets',offsets,'ColumnIds',columns,'Weights',values);
end
