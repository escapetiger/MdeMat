function [transform,info] = elementBasisTransform(recipe,geometry)
%ELEMENTBASISTRANSFORM Independent numeric physical-dual construction.
%   Method objects cache their own validated transforms. This stateless
%   operation applies only the explicitly supplied recipe and geometry.
[D,C]=mdemat.common.fem.elementDualMatrix(recipe,geometry);
[transform,condition]=solveDualTransform(D,C);nl=recipe.NDofs;nc=size(recipe.Coefficients,3);
if ~isequal(size(transform),[nc,nl])||~allfinite(transform)
    error('mdemat:fem:DualDimension','Candidate/dual dimensions are inconsistent.');
end
residual=norm(D*transform-eye(nl),inf);constraintResidual=norm(C*transform,inf);
if residual>5e-8||constraintResidual>5e-8*max(1,norm(C,inf)*norm(transform,inf))
    error('mdemat:fem:DualResidual','Physical dual construction failed its unscaled residual check.');
end
info=struct('ReciprocalCondition',condition,'DualResidual',residual, ...
    'ConstraintResidual',constraintResidual,'NCandidates',nc,'NDofs',nl,'CacheHit',false);
end
