function samples=interlevelSamples(fine,fineCoefficients,coarse,coarseCoefficients,pointsPerDimension)
%INTERLEVELSAMPLES Compare fields at common physical fine-cell quadrature.
%   Each fine cell must be contained in one coarse cell. Tensor grids retain
%   their existing ordered fast path. Simplicial cells locate a parent using
%   an interior point, certify containment of EVERY fine vertex, then sample
%   the actual coarse field in that cell. DG traces are never averaged.
%   No Richardson correction, extrapolation or nonnested transfer is applied.
arguments
    fine (1,1) mdemat.common.fem.Space
    fineCoefficients {mustBeFloat,mustBeFinite}
    coarse (1,1) mdemat.common.fem.Space
    coarseCoefficients {mustBeFloat,mustBeFinite}
    pointsPerDimension {mustBeNumeric,mustBeReal,mustBeVector,mustBeInteger,mustBePositive,mustBeFinite}
end
if fine.NDims~=coarse.NDims || fine.Element.ValueShape~=coarse.Element.ValueShape
    error('mdemat:analysis:NonNestedMesh','Fine/coarse physical dimensions and intrinsic value shapes must agree.');
end
tensor=isa(fine.Mesh,'mdemat.data.mesh.Grid') && isa(coarse.Mesh,'mdemat.data.mesh.Grid');
if tensor
    plan=mdemat.common.fem.nestedSamplingPlan(fine,coarse,pointsPerDimension);
    U=mdemat.common.fem.sampleField(fine,fineCoefficients,plan.FinePlan,valueLayout="componentsFirst");
    V=mdemat.common.fem.sampleField(coarse,coarseCoefficients,plan.CoarsePlan,valueLayout="componentsFirst");
    samples=struct('Fine',U,'Coarse',V,'Weights',plan.Weights,'Coordinates',plan.Coordinates);
    return
end
if ~ismatrix(coarseCoefficients) || size(coarseCoefficients,1)~=coarse.NGlobalDofs
    error('mdemat:fem:CoefficientShape','Coarse coefficients require canonical global rows.');
end
plan=mdemat.common.fem.samplingPlan(fine,pointsPerDimension);
np=size(plan.Coordinates,2);nv=fine.Element.ValueShape;nf=size(coarseCoefficients,2);
assert(16*np*(nv*(size(fineCoefficients,2)+nf)+fine.NDims)<=256*1024^2, ...
    'mdemat:fem:SamplingBudget','Interlevel samples exceed their explicit value-array budget.');
U=mdemat.common.fem.sampleField(fine,fineCoefficients,plan,valueLayout="componentsFirst");
centers=zeros(fine.NDims,fine.NMeshElements);vertices=cell(1,fine.NMeshElements);
for k=1:fine.NMeshElements
    geometry=fine.cellGeometry(k);vertices{k}=geometry.Vertices;
    centers(:,k)=mean(geometry.Vertices,2);
end
locations=mdemat.common.geometry.locatePoints(coarse.Mesh,centers);
if any(locations.Outside)
    error('mdemat:analysis:NonNestedMesh','A fine cell lies outside the coarse mesh.');
end
coarseVolume=0;
for k=1:coarse.NMeshElements
    geometry=coarse.cellGeometry(k);
    coarseVolume=coarseVolume+abs(geometry.Determinant)*coarse.Element.Geometry.magnitude();
end
fineVolume=sum(plan.Weights);
scale=max(abs([fineVolume,coarseVolume]));
if ~isfinite(scale) || scale<=0 || ...
        abs(fineVolume-coarseVolume)>4096*max(1,log2(fine.NMeshElements+1))*eps(scale)
    error('mdemat:analysis:NonNestedMesh','Fine and coarse meshes must cover the same physical volume.');
end
V=zeros(nv,np,nf,'like',full(coarseCoefficients([])));nq=size(plan.Nodes,2);
for k=1:fine.NMeshElements
    parent=[];
    candidates=locations.Cells(locations.Offsets(k):locations.Offsets(k+1)-1);
    for candidate=reshape(candidates,1,[])
        geometry=coarse.cellGeometry(candidate);
        xi=geometry.Jacobian\(vertices{k}-geometry.Origin);
        if ~any(mdemat.common.fem.internal.referenceOutside(coarse,xi,geometry,vertices{k}))
            parent=candidate;break
        end
    end
    if isempty(parent)
        error('mdemat:analysis:NonNestedMesh','Every fine-cell vertex must belong to one common coarse cell.');
    end
    columns=(k-1)*nq+(1:nq);
    value=mdemat.common.fem.evaluateField(coarse,coarseCoefficients,plan.Coordinates(:,columns), ...
        elements=parent,coordinateSystem="physical");
    V(:,columns,:)=reshape(value,nv,nq,nf);
end
samples=struct('Fine',U,'Coarse',V,'Weights',plan.Weights,'Coordinates',plan.Coordinates);
end
