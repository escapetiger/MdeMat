function selected=scientificTables(tables)
%SCIENTIFICTABLES Select retained measurements for the user-facing result.
% No table is recomputed, reduced or rounded. Metadata/configuration tables
% remain in the explicit raw result; they are not default scientific output.
arguments
    tables (1,1) struct
end
selected=struct();names=string(fieldnames(tables));priority=zeros(size(names));
for k=1:numel(names)
    value=tables.(names(k));if ~istable(value),continue;end
    columns=lower(string(value.Properties.VariableNames));name=lower(names(k));
    metadata=value.Properties.UserData;
    errors=any(errorColumns(columns,metadata));
    declared=false;
    if isstruct(metadata)&&isscalar(metadata)&&isfield(metadata,'ValueColumns')&& ...
            (ischar(metadata.ValueColumns)||isstring(metadata.ValueColumns)||iscellstr(metadata.ValueColumns))
        declared=any(ismember(columns,lower(string(metadata.ValueColumns))));
    end
    physical=any(contains(columns,["mass","energy","entropy","momentum","residual","l2distance"]));
    named=any(contains(name,["accuracy","error","boundary","diagnostic","velocity","benchmark"]));
    timing=any(contains(name,["benchmark","timing"]))&&any(contains(columns,["second","byte","memory"]));
    if ~(errors||physical||named||timing||declared),continue;end
    priority(k)=1+double(errors);
end
% Error accuracy comes first. Stable ordering preserves all actual method
% groups and their labels rather than combining unrelated experiments.
[~,order]=sort(priority,'descend');
for k=reshape(order,1,[])
    if priority(k)>0,selected.(names(k))=tables.(names(k));end
end
end
