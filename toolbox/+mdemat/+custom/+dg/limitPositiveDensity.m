function [limited,info]=limitPositiveDensity(space,coefficients,method)
%LIMITPOSITIVEDENSITY Scale scalar DG fluctuations about the actual mean.
% Zhang-Shu preserves each nonnegative cell mean and enforces positivity at
% volume quadrature points. Negative means become zero. 'cutoff' changes
% negative means to zero and retains their zero-mean fluctuations.
% The constant coefficient vector and mean functional are computed from
% the actual basis; no modal coefficient is presumed to be the average.
if nargin<3, method="zhang_shu"; end
method=lower(string(method));
if ~any(method==["zhang_shu","cutoff"])
    error('mdemat:dg:LimiterType','Unknown positivity limiter.');
end
if space.Conformity~="L2"||space.Element.ValueShape~=1
    error('mdemat:dg:LimiterSpace','The positivity limiter requires an independent scalar DG space.');
end
if ~isnumeric(coefficients)||~isreal(coefficients)||any(~isfinite(coefficients(:)))||size(coefficients,1)~=space.NGlobalDofs
    error('mdemat:dg:LimiterCoefficients','Density coefficients must be finite real global columns.');
end
limited=coefficients; ne=space.NMeshElements; nf=size(coefficients,2);
means=zeros(ne,nf); minima=means; theta=ones(ne,nf);
for cell=1:ne
    ix=space.dofIndices(cell); C=coefficients(ix,:);
    if isempty(space.Element.Recipe)
        element=space.Element; xi=element.Volume.Nodes; w=element.Volume.Weights;
        B=element.eval(xi,eye(element.NDofs));
        constant=element.solveMoments(conj(B)*w(:));
    else
        [xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,2*space.Element.EmbeddedSuperdegree+2);
        t=mdemat.common.fem.cellTabulation(space,xi,elements=cell,derivativeOrder=0);
        B=reshape(t.Values,space.NLocalDofs,[]);
        constant=mdemat.common.fem.applyElementDofs(space.Element.Recipe,space.cellGeometry(cell),1);
    end
    meanFunctional=(B*w(:)).'/sum(w);
    if norm(B.'*constant-1,inf)>1e-9||abs(meanFunctional*constant-1)>1e-9
        error('mdemat:dg:LimiterConstant','The spatial basis does not reproduce constants.');
    end
    average=meanFunctional*C; U=B.'*C; minimum=min(U,[],1);
    means(cell,:)=average; minima(cell,:)=minimum;
    if method=="zhang_shu"
        factor=ones(1,nf); mask=minimum<0 & average>=0;
        factor(mask)=average(mask)./(average(mask)-minimum(mask));
        factor=min(1,max(0,factor)); theta(cell,:)=factor;
        C=constant*average+(C-constant*average).*factor;
        C(:,average<0)=0;
    else
        C=C+constant*(max(0,average)-average);
    end
    limited(ix,:)=C;
end
info=struct('OriginalMeans',means,'Means',max(0,means),'SampleMinima',minima,'Theta',theta);
end
