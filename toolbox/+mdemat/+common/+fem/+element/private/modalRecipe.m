function recipe = modalRecipe(cellType,degree)
%MODALELEMENT Orthonormal reference-cell modal Pp/Qp discontinuous element.
% Coefficients are Gram-dual moments, never samples at presumed nodes.
arguments
    cellType
    degree (1,1) double {mustBeInteger,mustBeNonnegative}
end
if degree>4, error('mdemat:fem:Degree','Modal degree must be between zero and four.'); end
r=mdemat.common.fem.elementRecipe(cellType,"Modal",degree,"L2");
r.DualVariant="orthonormalReferenceMoments"; d=size(r.ReferenceVertices,1);
for j=1:size(r.Coefficients,3)
    q=mdemat.common.fem.elementDof(d,1,j,"scalarMoment",d);
    q.TestExponents=r.Exponents; q.TestCoefficients=r.Coefficients(:,1,j);
    q.Variant="reference"; r.Dofs(end+1,1)=q;
end
r.NDofs=numel(r.Dofs); recipe=r;
end
