function item = radiationCase(config,state,result)
%RADIATIONCASE Retain every scan result without retaining transient caches.
if isfield(result,'state'),result=rmfield(result,'state');end
% Display samples belong to the final selected result, not every scan row.
if isfield(result,'References'),result=rmfield(result,'References');end
item=struct('Config',config,'Solution',state.Dofs,'Result',result);
end
