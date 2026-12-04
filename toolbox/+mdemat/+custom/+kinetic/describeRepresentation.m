function description=describeRepresentation(object)
%DESCRIBEREPRESENTATION Fixed descriptors for method-specific combinations.
data=struct();
switch class(object)
    case 'mdemat.custom.kinetic.WeightedSumSpace'
        tag='space.sum'; data.lhs=part(object.Lhs); data.rhs=part(object.Rhs);
        data.lhsWeight=object.LhsWeight; data.rhsWeight=object.RhsWeight;
    case 'mdemat.custom.kinetic.ScaledAffineSpace'
        tag='space.scaled-global'; data.space=part(object.Space); data.scales=object.scales;
    case 'mdemat.custom.kinetic.AngularSampleSpace'
        tag='space.angular-samples';data.basis=mdemat.data.function.describeRepresentation(object.Basis);
        data.domain=mdemat.data.geometry.describeRepresentation(object.Domain);
        data.projection=mdemat.common.integrate.describeRepresentation(object.Projection);
        data.mass=object.Mass;data.design=object.Design;data.reduction=object.DimReduction;
        policy=object.coefficientPolicy();data.autoMass=policy.AutoMass;data.autoDesign=policy.AutoDesign;
        description=struct('schemaVersion',3,'type',tag,'data',data);return
    otherwise
        error('mdemat:persistence:UnsupportedRepresentation','No kinetic descriptor for %s.',class(object));
end
description=struct('schemaVersion',1,'type',tag,'data',data);
end
function description=part(object)
if isnumeric(object) && isempty(object)
    description=struct('schemaVersion',1,'type','space.empty','data',struct());
elseif isa(object,'mdemat.common.spm.SpectralSpace')
    description=mdemat.common.spm.describeSpace(object);
else
    description=mdemat.custom.kinetic.describeRepresentation(object);
end
end
