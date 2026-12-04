function fields = plotReferenceFields(space, exacts, components, plan, time)
%PLOTREFERENCEFIELDS Adapt spatial references to the same explicit value views.
arguments
    space (1, 1) mdemat.common.fem.Space
    exacts (1, 1) struct
    components (1, 1) struct
    plan (1, 1) struct
    time = []
end
fields = struct();
names = fieldnames(components);
for index = 1:numel(names)
    name = names{index}; ids = components.(name);
    if isempty(ids) || ~isfield(exacts, name) || isempty(exacts.(name)), continue; end
    nv=space.Element.ValueShape;layout="componentsFirst";if nv==1,layout="flat";end
    values=mdemat.common.fem.referenceValues(space,exacts.(name),plan,time,valueLayout="componentsFirst",callbackLayout=layout);
    nf=size(values,3);values=reshape(permute(values,[1,3,2]),nv*nf,[]);
    ids=double(ids(:).');
    if any(ids>size(values,1))
        error('mdemat:execution:plotReferenceFields:Components','Reference field %s omits selected physical component/field pairs.',name);
    end
    view=mdemat.common.fem.internal.sampleView(values(ids,:),ids,plan,nv,nf);
    fields.(name) = view;
end
end
