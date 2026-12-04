function description=describeSpace(object)
%DESCRIBESPACE Fixed numeric descriptors for global spectral representations.
data=struct();
if isa(object,'mdemat.common.spm.SpectralSpace')
        tag='space.spectral-global';
        data.basis=mdemat.data.function.describeRepresentation(object.Basis);
        if isempty(object.Domain)
            data.domain=struct('schemaVersion',1,'type','space.empty','data',struct());
        else
            data.domain=mdemat.data.geometry.describeRepresentation(object.Domain);
        end
        data.measure=object.Measure;
        projection=object.Projection;
        if isempty(projection)
            data.projection=struct('schemaVersion',1,'type','space.empty','data',struct());
        elseif isa(projection,'mdemat.common.spm.HermiteProjection')
            data.projection=mdemat.common.spm.describeSpace(projection);
        else
            data.projection=mdemat.common.integrate.describeRepresentation(projection);
        end
        data.mass=object.Mass;data.design=object.Design;data.representation=object.RepresentationType;data.reduction=object.DimReduction;
        policy=object.coefficientPolicy();data.autoMass=policy.AutoMass;data.autoDesign=policy.AutoDesign;
        version=3;
        if ~strcmp(class(object),'mdemat.common.spm.SpectralSpace') %#ok<STISA> Derived algorithms require a trusted prototype.
            tag='space.spectral-method';data.identity=object.algorithmIdentity();version=1;
        end
        description=struct('schemaVersion',version,'type',tag,'data',data);return
elseif strcmp(class(object),'mdemat.common.spm.HermiteProjection') %#ok<STISA> This schema describes the exact builtin value type.
        tag='quadrature.hermite-physical'; data.dimensions=object.NDims;
        data.order=object.Order; data.temperature=object.Temperature;
else
        error('mdemat:persistence:UnsupportedRepresentation','No spectral descriptor for %s.',class(object));
end
description=struct('schemaVersion',1,'type',tag,'data',data);
end
