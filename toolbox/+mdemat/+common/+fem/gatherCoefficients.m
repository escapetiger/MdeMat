function local=gatherCoefficients(space,coefficients,elements)
%GATHERCOEFFICIENTS Gather global dual coefficients as nl-by-ne-by-nFields.
if nargin<3,elements=1:space.NMeshElements;end
assert(isnumeric(coefficients)&&ismatrix(coefficients)&&size(coefficients,1)==space.NGlobalDofs&& ...
    all(isfinite(coefficients),'all'),'mdemat:fem:CoefficientShape','Expected finite ng-by-nFields coefficients.');
ids=space.dofIndices(elements);
local=reshape(coefficients(ids(:),:),space.NLocalDofs,numel(elements),size(coefficients,2));
end
