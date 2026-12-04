function tabulation = cellTabulation(space,xi,options)
%CELLTABULATION Physical basis tables through the actual Element stages.
% Values nl x nv x nq x ne; Gradients nl x nv x d x nq x ne;
% scalar Hessians nl x d x d x nq x ne. Repeated selections retain order.
arguments
    space
    xi double
    options.elements = 1:space.NMeshElements
    options.derivativeOrder (1,1) double {mustBeInteger,mustBeNonnegative} = 2
end
element=space.Element;d=element.NDims;nv=element.ValueShape;nl=element.NDofs;
ids=reshape(options.elements,1,[]);nq=size(xi,2);ne=numel(ids);
if size(xi,1)~=d||~isreal(xi)||any(~isfinite(xi),'all')||options.derivativeOrder>2
    error('mdemat:fem:TabulationPoints','Reference points/order are invalid.');
end
if ~isnumeric(ids)||~isreal(ids)||any(~isfinite(ids))||any(ids~=fix(ids))||any(ids<1|ids>space.NMeshElements)
    error('mdemat:fem:ElementSelection','Element IDs must be valid finite integers.');
end
% The first accepted physical table determines precision and complexity.
% Allocate each full selected-cell array once, rather than constructing an
% unused double table and immediately allocating the typed table again.
V=[];G=[];H=[];div=[];curl=[];intrinsicVector=nv==d&&d>1;
if intrinsicVector
    if d==2,ncurl=1;else,ncurl=3;end
end
if ne==0
    V=zeros(nl,nv,nq,0);G=zeros(nl,nv,d,nq,0);
    if nv==1,H=zeros(nl,d,d,nq,0);end
    if intrinsicVector,div=zeros(nl,1,nq,0);curl=zeros(nl,ncurl,nq,0);end
end
diagnostics=cell(1,ne);
for e=1:ne
    local=element.tabulateCell(space.cellGeometry(ids(e)),xi,options.derivativeOrder);
    if e==1
        V=zeros(nl,nv,nq,ne,'like',local.Values);G=zeros(nl,nv,d,nq,ne,'like',local.Gradients);
        if nv==1,H=zeros(nl,d,d,nq,ne,'like',local.Hessians);end
        if intrinsicVector,div=zeros(nl,1,nq,ne,'like',local.Divergence);curl=zeros(nl,ncurl,nq,ne,'like',local.Curl);end
    end
    if ~isreal(local.Values)&&isreal(V),V=complex(V);end
    if ~isreal(local.Gradients)&&isreal(G),G=complex(G);end
    if ~isreal(local.Hessians)&&isreal(H),H=complex(H);end
    V(:,:,:,e)=local.Values;G(:,:,:,:,e)=local.Gradients;
    if nv==1,H(:,:,:,:,e)=local.Hessians;end
    if intrinsicVector,div(:,:,:,e)=local.Divergence;curl(:,:,:,e)=local.Curl;end
    diagnostics{e}=local.ConstructionDiagnostics;
end
tabulation=struct('Values',V,'Gradients',G,'Hessians',H,'Divergence',div, ...
    'Curl',curl,'BasisConvention',"physicalDual",'SpaceId',space.Identity, ...
    'Elements',ids,'DerivativeOrder',options.derivativeOrder, ...
    'ConstructionDiagnostics',{diagnostics});
end
