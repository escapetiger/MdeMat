function dataset = sampledDataset(data, options)
%SAMPLEDDATASET Adapt the retained sampled-study value layout at its boundary.
%   DATA.x is dimension-by-points; other fields are points-by-components.
%   A monotone 1D sample sequence is explicitly an ordered axis. Other point
%   sets remain points, without invented topology or independently sorted data.
%   Supply connectivity=edges for a declared trace/line graph. Otherwise draw
%   unordered/repeated coordinates with plotField mode="points"; line drawing
%   correctly requires connectivity rather than sorting DG traces.
arguments
    data (1,1) struct
    options.connectivity {mustBeNumeric}
end
fields=struct();
if isempty(fieldnames(data))
    dataset=struct('Type','fixed','Data',fields);return;
end
if ~isfield(data,'x')||~isnumeric(data.x)||~ismatrix(data.x)
    error('mdemat:execution:sampledDataset:Coordinates','Supply the saved physical points in x.');
end
points=data.x;names=setdiff(fieldnames(data),{'x'},'stable');
for index=1:numel(names)
    name=names{index};values=data.(name);
    if ~isnumeric(values)||~ismatrix(values)||size(values,1)~=size(points,2)
        error('mdemat:execution:sampledDataset:Values','Saved fields require one row per point.');
    end
    if isfield(options,'connectivity')
        view=mdemat.data.sample.fieldSamples(values.',coordinates=points,connectivity=options.connectivity);
    elseif size(points,1)==1 && (size(points,2)<2 || all(diff(points)>0)||all(diff(points)<0))
        view=mdemat.data.sample.fieldSamples(values.', axes={points});
    else
        view=mdemat.data.sample.fieldSamples(values.', coordinates=points);
    end
    fields.(name)=view;
end
dataset=struct('Type','fixed','Data',fields);
end
