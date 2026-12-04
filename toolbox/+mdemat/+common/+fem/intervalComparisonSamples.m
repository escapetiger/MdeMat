function samples = intervalComparisonSamples(fine, fineCoefficients, coarse, coarseCoefficients, pointsPerInterval)
%INTERVALCOMPARISONSAMPLES Compare scalar DG fields on two affine interval meshes.
%   The meshes need not be nested or uniformly spaced. Positive Gauss points
%   lie inside every interval of the union of BOTH physical vertex sets.
%   Consequently neither field crosses a DG interface within an integration
%   piece, and each side is evaluated in its own containing cell. Values are
%   never averaged across traces. Periodic endpoints have zero measure and
%   are not identified in this dx integration.
%
%   Fine/Coarse have shape 1-by-nPoints-by-nFields. Coefficient columns are
%   independent scalar fields, not intrinsic vector components. Weights and
%   Coordinates share the physical point ordering. With q Gaussian nodes,
%   each polynomial piece of degree <= 2*q-1 is integrated exactly to roundoff.
arguments
    fine (1,1) mdemat.common.fem.Space
    fineCoefficients {mustBeFloat,mustBeFinite}
    coarse (1,1) mdemat.common.fem.Space
    coarseCoefficients {mustBeFloat,mustBeFinite}
    pointsPerInterval (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
end
assert(fine.NDims==1 && coarse.NDims==1 && ...
    fine.Element.ValueShape==1 && coarse.Element.ValueShape==1, ...
    'mdemat:fem:IntervalComparison','Use scalar affine interval spaces.');
assert(ismatrix(fineCoefficients) && size(fineCoefficients,1)==fine.NGlobalDofs && ...
    ismatrix(coarseCoefficients) && size(coarseCoefficients,1)==coarse.NGlobalDofs, ...
    'mdemat:fem:CoefficientShape','Coefficients require global rows and independent field columns.');
[firstBreaks,firstCells] = intervalPartition(fine);
[secondBreaks,secondCells] = intervalPartition(coarse);
assert(isequal(firstBreaks([1,end]),secondBreaks([1,end])), ...
    'mdemat:fem:IntervalDomain','Compared meshes must cover the same physical interval.');
breaks = unique([firstBreaks,secondBreaks]);
widths = diff(breaks); pieces = numel(widths);
assert(pointsPerInterval<=floor(2e7/max(1,pieces)) && ...
    16*pointsPerInterval*pieces*(2+size(fineCoefficients,2)+size(coarseCoefficients,2))<=256*1024^2, ...
    'mdemat:fem:SamplingBudget','Interval comparison exceeds its explicit sample budget.');
rule = mdemat.common.integrate.GaussLegendreRule(1);
[nodes,weights] = rule.generate(mdemat.data.geometry.Orthotope([0,1]),pointsPerInterval);
coordinates = nodes(:).*widths+breaks(1:end-1);
physicalWeights = weights(:).*widths;
% Ownership is assigned to integration pieces, not rounded point positions.
% Midpoints are interior whenever the physical segment is representable.
midpoints = breaks(1:end-1)+widths/2;
firstOwner = firstCells(discretize(midpoints,firstBreaks));
secondOwner = secondCells(discretize(midpoints,secondBreaks));
U = reconstruct(fine,fineCoefficients,coordinates,firstOwner);
V = reconstruct(coarse,coarseCoefficients,coordinates,secondOwner);
samples = struct('Fine',U,'Coarse',V,'Weights',physicalWeights(:).', ...
    'Coordinates',coordinates(:).','Breaks',breaks,'Measure',"dx", ...
    'TracePolicy',"interior values on the joint interval partition");
end

function [breaks,cells] = intervalPartition(space)
mesh = space.Mesh;
if isa(mesh,'mdemat.data.mesh.Grid')
    breaks = mesh.Vertices{1}; cells = 1:mesh.NElements;
elseif isa(mesh,'mdemat.data.mesh.Triangulation')
    vertices = reshape(mesh.Vertices(mesh.Elements(:)),size(mesh.Elements));
    lower = min(vertices,[],2); upper = max(vertices,[],2);
    [lower,cells] = sort(lower);
    upper = upper(cells);
    assert(all(upper>lower) && isequal(lower(2:end),upper(1:end-1)), ...
        'mdemat:fem:IntervalPartition','Cells must form a nonoverlapping, gap-free interval partition.');
    breaks = [lower.',upper(end)]; cells = cells.';
else
    error('mdemat:fem:IntervalComparison','Use Grid or Triangulation interval meshes.');
end
end

function values = reconstruct(space,coefficients,coordinates,owners)
nq = size(coordinates,1); nf = size(coefficients,2);
values = zeros(nq,size(coordinates,2),nf,'like',full(coefficients([])));
for cellId = unique(owners)
    pieces = find(owners==cellId);
    geometry = space.cellGeometry(cellId);
    x = reshape(coordinates(:,pieces),1,[]);
    reference = geometry.Jacobian\(x-geometry.Origin);
    y = space.eval(reference,coefficients,EI=cellId,coefficientLayout="global");
    values(:,pieces,:) = reshape(y,nq,numel(pieces),nf);
end
values = reshape(values,1,numel(coordinates),nf);
end
