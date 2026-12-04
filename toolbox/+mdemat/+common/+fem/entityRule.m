function [xi,w,X,eta,jacobian] = entityRule(entity,polynomialDegree)
%ENTITYRULE Canonical entity quadrature, before physical measure scaling.
% xi/X are d x nq; eta is entityDim x nq; w integrates parameter measure.
% Multiply w by jacobian for physical entity measure. For a vertex both are 1.
k=entity.Dimension;
if k==0
    eta=zeros(0,1); w=1;
elseif k==1
    [eta,w]=mdemat.common.fem.referenceRule("interval",polynomialDegree);
elseif lower(string(entity.Type))=="simplex"
    if k==2, type="triangle"; else, type="tetrahedron"; end
    [eta,w]=mdemat.common.fem.referenceRule(type,polynomialDegree);
else
    if k==2, type="quadrilateral"; else, type="hexahedron"; end
    [eta,w]=mdemat.common.fem.referenceRule(type,polynomialDegree);
end
[xi,X,~,jacobian]=mdemat.common.fem.entityEmbedding(entity,eta);
end
