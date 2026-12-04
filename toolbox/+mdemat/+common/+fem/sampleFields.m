function fields=sampleFields(space,dofs,components,plan)
%SAMPLEFIELDS Adapt intrinsic component/field axes to labelled display rows.
% Row ID = physicalComponent + (field-1)*ValueShape. For scalar spaces this
% equals the coefficient-column ID. Source IDs remain explicit.
arguments
    space (1,1) mdemat.common.fem.Space
    dofs (1,1) struct
    components (1,1) struct
    plan (1,1) struct
end
fields=struct();names=fieldnames(components);nv=space.Element.ValueShape;
for k=1:numel(names)
    name=names{k};ids=components.(name);
    if isempty(ids)||~isfield(dofs,name)||isempty(dofs.(name)),continue;end
    mustBeNumeric(ids);mustBeVector(ids);mustBePositive(ids);mustBeInteger(ids);mustBeFinite(ids);ids=double(ids(:).');
    nf=size(dofs.(name),2);
    if numel(unique(ids))~=numel(ids)||any(ids>nv*nf)
        error('mdemat:fem:plotFieldSamples:Components','Selected IDs must identify physical component/field pairs in %s.',name);
    end
    selectedFields=unique(ceil(ids/nv),'stable');
    [~,fieldRows]=ismember(ceil(ids/nv),selectedFields);
    rows=mod(ids-1,nv)+1+(fieldRows-1)*nv;
    values=mdemat.common.fem.sampleField(space,dofs.(name)(:,selectedFields),plan,valueLayout="componentsFirst");
    values=reshape(permute(values,[1,3,2]),nv*numel(selectedFields),[]);
    fields.(name)=mdemat.common.fem.internal.sampleView(values(rows,:),ids,plan,nv,nf);
end
end
