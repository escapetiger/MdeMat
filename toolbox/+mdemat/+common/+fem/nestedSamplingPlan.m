function plan = nestedSamplingPlan(fine, coarse, pointsPerDimension)
%NESTEDSAMPLINGPLAN Common physical quadrature on nested tensor grids.
%   P = nestedSamplingPlan(FINE,COARSE,NP) supports an integer refinement ratio
%   per axis, including equal grids. NP is the quadrature count per fine-cell
%   axis. FineNodes/CoarseNodes sample the same physical points, ordered by
%   fine cell within coarse cell, then coarse cell. FineDofIndices reorders
%   the fine coefficient rows for this ordering. Weights includes coarse-cell
%   Jacobians and subcell scaling. This computes no Richardson correction.
arguments
    fine (1,1) mdemat.common.fem.Space
    coarse (1,1) mdemat.common.fem.Space
    pointsPerDimension {mustBeNumeric, mustBeReal, mustBeVector, mustBeInteger, ...
        mustBePositive, mustBeFinite}
end
if ~isa(fine.Mesh,'mdemat.data.mesh.Grid') || ~isa(coarse.Mesh,'mdemat.data.mesh.Grid') || ...
        fine.NDims ~= coarse.NDims || ...
        ~isa(fine.Element.Geometry,'mdemat.data.geometry.Orthotope') || ...
        ~isa(coarse.Element.Geometry,'mdemat.data.geometry.Orthotope')
    error('mdemat:analysis:NonNestedMesh', 'Nested sampling requires equal-dimensional tensor grids.');
end
ratio = fine.Mesh.Resolution./coarse.Mesh.Resolution;
if any(ratio < 1 | ratio ~= fix(ratio))
    error('mdemat:analysis:NonNestedMesh', 'Fine resolution must be an integer multiple per axis.');
end
for dimension = 1:fine.NDims
    axis = coarse.Mesh.Vertices{dimension};
    expected = zeros(1, (numel(axis)-1)*ratio(dimension)+1);
    for cellIndex = 1:numel(axis)-1
        expected((cellIndex-1)*ratio(dimension)+(1:ratio(dimension))) = ...
            axis(cellIndex)+(axis(cellIndex+1)-axis(cellIndex))*(0:ratio(dimension)-1)/ratio(dimension);
    end
    expected(end) = axis(end);
    actual = fine.Mesh.Vertices{dimension};
    if numel(actual) ~= numel(expected) || ~isequal(actual([1, end]), axis([1, end]))
        error('mdemat:analysis:NonNestedMesh', 'Nested grids require the same physical endpoints.');
    end
    % Roundoff at translated coordinates must not swallow a significant
    % fraction of a cell; unit-scale eps would accept unrelated tiny domains.
    ulps = max(eps(abs(actual)), eps(abs(expected)));
    tolerance = min(64*ulps, sqrt(eps)*min(diff(axis)));
    if any(abs(actual-expected) > tolerance)
        error('mdemat:analysis:NonNestedMesh', 'Fine vertices must subdivide the supplied coarse cells.');
    end
end
finePlan=mdemat.common.fem.samplingPlan(fine,pointsPerDimension);
nodes=finePlan.ReferenceNodes;referenceWeights=finePlan.ReferenceWeights;
childIndexer=mdemat.data.index.MultiIndexer(shape=ratio);
children=childIndexer.linearToMulti((1:prod(ratio)).');
coarseIndexer=mdemat.data.index.MultiIndexer(shape=coarse.Mesh.Resolution);
fineIndexer=mdemat.data.index.MultiIndexer(shape=fine.Mesh.Resolution);
coarseCells=coarseIndexer.linearToMulti((1:coarse.NMeshElements).');
coarseNodes=zeros(fine.NDims,size(nodes,2)*prod(ratio));elementIndices=zeros(fine.NMeshElements,1);
fbox=fine.Element.Geometry.BBox(:);cbox=coarse.Element.Geometry.BBox(:);
flo=fbox(1:2:end);fw=fbox(2:2:end)-flo;clo=cbox(1:2:end);cw=cbox(2:2:end)-clo;
for child=1:size(children,1)
    columns=(child-1)*size(nodes,2)+(1:size(nodes,2));
    coarseNodes(:,columns)=clo+((children(child,:).'-1)+(nodes-flo)./fw).*(cw./ratio(:));
end
for e=1:coarse.NMeshElements
    multi=(coarseCells(e,:)-1).*ratio+children;
    elementIndices((e-1)*prod(ratio)+(1:prod(ratio)))=fineIndexer.multiToLinear(multi);
end
finePlan=mdemat.common.fem.samplingPlan(fine,pointsPerDimension,elements=elementIndices);
dofIndices=reshape(fine.dofIndices(elementIndices),[],1);
coarseWeights=repmat(referenceWeights,1,prod(ratio))*prod(cw./fw./ratio(:));
ids=1:coarse.NMeshElements;
coordinates=mdemat.common.fem.internal.samplingCoordinates(coarse,coarseNodes,ids);
weights=zeros(numel(coarseWeights),numel(ids));
for k=1:numel(ids),g=coarse.cellGeometry(ids(k));weights(:,k)=coarseWeights(:)*abs(g.Determinant);end
coarsePlan=struct('Nodes',coarseNodes,'ReferenceNodes',coarseNodes,'ReferenceWeights',coarseWeights, ...
    'Coordinates',coordinates,'Weights',reshape(weights,1,[]),'Elements',ids, ...
    'ElementCount',numel(ids),'Identity',mdemat.common.fem.internal.samplingIdentity(coarse,coarseNodes,coarseWeights,"nestedQuadrature",ids));
plan=struct('FineNodes',nodes,'CoarseNodes',coarseNodes,'FineDofIndices',dofIndices, ...
    'FineElementIndices',elementIndices,'Weights',coarsePlan.Weights,'Coordinates',coordinates, ...
    'RefinementRatio',ratio,'PointsPerDimension',finePlan.PointsPerDimension, ...
    'FinePlan',finePlan,'CoarsePlan',coarsePlan);
end
