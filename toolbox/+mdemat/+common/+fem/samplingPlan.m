function plan=samplingPlan(space,pointsPerDimension,options)
%SAMPLINGPLAN Positive physical quadrature, bound to exact space and rule data.
% Nodes are reference d-by-nq; Coordinates/Weights are flattened point-first
% within the selected cells. Native simplex cells use positive Duffy rules.
% Counts prescribe Gaussian points per parameter axis, not FE degree.
arguments
    space (1,1) mdemat.common.fem.Space
    pointsPerDimension {mustBeNumeric,mustBeReal,mustBeVector,mustBeInteger,mustBePositive,mustBeFinite}
    options.elements = 1:space.NMeshElements
end
d=space.NDims;counts=double(pointsPerDimension(:).');
if isscalar(counts),counts=repmat(counts,1,d);end
if numel(counts)~=d,error('mdemat:analysis:InvalidSampling','Supply one Gaussian count per reference parameter axis.');end
elements=reshape(options.elements,1,[]);space.dofIndices(elements);
pointCount=1;
for count=counts
    assert(pointCount<=floor(2e7/count),'mdemat:fem:SamplingBudget','Reference sampling exceeds its point budget.');pointCount=pointCount*count;
end
assert(pointCount<=floor(2e7/max(1,d*numel(elements))),'mdemat:fem:SamplingBudget','Physical sampling exceeds its coordinate budget.');
if isempty(space.Element.Recipe)&&~isempty(space.Element.Volume)&&isa(space.Element.Geometry,'mdemat.data.geometry.Orthotope')
    % Preserve the exact compiled Grid rule/axis ordering.
    integrator=space.Element.Volume;integrator.setPoints(space.Element.Geometry,counts);
    nodes=integrator.Nodes;w=integrator.Weights(:).';
else
    [nodes,w]=mdemat.common.fem.internal.samplingRule(space,counts);
end
coordinates=mdemat.common.fem.internal.samplingCoordinates(space,nodes,elements);
weights=zeros(numel(w),numel(elements));
for k=1:numel(elements),g=space.cellGeometry(elements(k));weights(:,k)=w(:)*abs(g.Determinant);end
plan=struct('Nodes',nodes,'ReferenceNodes',nodes,'ReferenceWeights',w, ...
    'Coordinates',coordinates,'Weights',reshape(weights,1,[]),'PointsPerDimension',counts, ...
    'Elements',elements,'ElementCount',numel(elements),'Permutation',1:size(coordinates,2), ...
    'PointElementIds',repelem(elements,numel(w)),'TraceIds',repmat(1:numel(w),1,numel(elements)), ...
    'Identity',mdemat.common.fem.internal.samplingIdentity(space,nodes,w,"quadrature",elements));
end
