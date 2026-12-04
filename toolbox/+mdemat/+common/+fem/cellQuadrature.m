function rule = cellQuadrature(space, options)
%CELLQUADRATURE Affine physical quadrature; explicit empty selections stay empty.
% Coordinates d-by-nq-by-ne; Weights 1-by-nq-by-ne include physical measure.
arguments
    space
    options.elements (1,:) double = 1:space.NMeshElements
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative} = 2*space.Element.EmbeddedSuperdegree+2
end
ids=mdemat.common.fem.internal.selection(space,options.elements);
[xi,w]=mdemat.common.fem.referenceRule(space.Element.CellType,options.degree);
nq=size(xi,2);ne=numel(ids);d=space.NDims;
X=zeros(d,nq,ne);W=zeros(1,nq,ne);
for k=1:ne
    g=space.cellGeometry(ids(k));X(:,:,k)=g.Origin+g.Jacobian*xi;
    W(1,:,k)=abs(g.Determinant)*w;
end
rule=struct('ReferenceCoordinates',xi,'Coordinates',X,'Weights',W, ...
    'Elements',ids,'SpaceId',space.Identity,'Degree',options.degree);
end
