function view=sampleView(values,ids,plan,nv,nfields)
% Adapt explicit physical-component/field rows to plain graphics value data.
permutation=plan.Permutation;
args={'elementIds',plan.PointElementIds(permutation),'traceIds',plan.TraceIds(permutation)};
if isfield(plan,'Axes')
    args=[{'axes',plan.Axes},args];
else
    if isfield(plan,'Connectivity'),args=[args,{'connectivity',plan.Connectivity}];end
    args=[{'coordinates',plan.Coordinates(:,permutation)},args];
end
view=mdemat.data.sample.fieldSamples(values(:,permutation),ids,args{:});
view.ValueShape=nv;view.FieldCount=nfields;
view.ComponentIndexing="physicalComponent+(field-1)*ValueShape";
view.SamplingSpaceId=plan.Identity.SpaceId;
end
