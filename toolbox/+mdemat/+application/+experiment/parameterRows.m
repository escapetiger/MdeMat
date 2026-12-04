function [rows,info]=parameterRows(definition,parameters,effective,origins)
%PARAMETERROWS Describe option names, values and their actual provenance.
% Columns are Name, Value and Source. This is a data codec, not an editable
% table contract: an inherited displayed value is never an implicit override.
arguments
    definition (1,1) struct
    parameters (1,1) struct = struct()
    effective (1,1) struct = struct()
    origins (1,1) struct = struct()
end
items=definition.Parameters(string({definition.Parameters.Name})~="runtime");
rows=cell(numel(items),3);
info=repmat(mdemat.application.experiment.parameterInfo(definition,"runtime"),1,numel(items));
for index=1:numel(items)
    item=items(index);key=char(item.Name);present=isfield(parameters,key);
    value=item.Default;origin="default";
    if isfield(effective,key),value=effective.(key);end
    if isfield(origins,key),origin=string(origins.(key));end
    if present,value=parameters.(key);origin="explicit";end
    encoded=encode(value,item);
    info(index)=mdemat.application.experiment.parameterInfo(definition,string(key));
    rows(index,:)={char(item.Name),char(encoded),char(origin)};
end
end
function text=encode(value,item)
if item.Kind=="string"&&item.Shape=="scalar"&&(ischar(value)||isstring(value)&&isscalar(value))
    text=string(value);
else
    text=mdemat.application.experiment.formatOptionsJSON(value);
end
end
