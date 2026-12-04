function recipe = elementRecipe(cellType,family,degree,conformity,valueShape)
%ELEMENTRECIPE Numeric finite-element construction record; no callbacks or caches.
arguments
    cellType
    family (1,1) string
    degree (1,1) double {mustBeFinite,mustBeInteger,mustBeNonnegative}
    conformity (1,1) string
    valueShape (1,1) double {mustBeInteger,mustBePositive} = 1
end
t=mdemat.data.mesh.referenceCell(cellType);
if t.Type=="simplex"
    kind="P";
else
    kind="Q";
end
% Bound the dense local construction before generating any product arrays.
% This is a workspace budget, not an accuracy claim for very high degrees.
if kind=="P"
    logCount=sum(log(degree+(1:t.NDims)))-gammaln(t.NDims+1);
else
    logCount=t.NDims*log(degree+1);
end
count=exp(logCount);quadratureCount=max(1,ceil((2*degree+t.NDims)/2))^t.NDims;
estimatedBytes=16*(count*quadratureCount+2*valueShape^2*count^2);
assert(isfinite(estimatedBytes)&&estimatedBytes<=128*2^20, ...
    'mdemat:fem:ConstructionBudget','Local polynomial construction exceeds the 128 MiB workspace budget.');
E=mdemat.common.fem.polynomialExponents(t.NDims,degree,kind);
% Weighted QR gives scaled orthonormal candidates in the reference cell.
% It avoids both raw physical-coordinate Vandermondes and Gram inversion.
[x,w]=mdemat.common.fem.referenceRule(t.CellType,2*degree);
M=ones(size(E,1),size(x,2));
for a=1:t.NDims, M=M.*x(a,:).^E(:,a); end
[~,R]=qr(M.'.*sqrt(w.'),0);
coefficients=reshape(R\eye(size(R)),size(E,1),1,size(E,1));
recipe=struct('Family',family,'CellType',t.CellType,'Degree',degree, ...
    'DegreeConvention',"polynomial",'Conformity',conformity,'ValueShape',valueShape, ...
    'EmbeddedSubdegree',degree,'EmbeddedSuperdegree',degree,'MappingKind',"identity", ...
    'DualVariant',"",'ReferenceVertices',t.Vertices,'Entities',{t.Entities}, ...
    'Exponents',E,'Coefficients',coefficients, ...
    'Dofs',repmat(mdemat.common.fem.elementDof(0,1,1,"value",t.NDims),0,1), ...
    'NDofs',0,'Constraints',"");
end
