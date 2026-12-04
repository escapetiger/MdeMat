function [data,requiresPrototype]=rootIdentityData(value)
%ROOTIDENTITYDATA Describe runtime bindings without serializing executable code.
requiresPrototype=false;
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    data=value;
elseif isstruct(value)
    if ~isscalar(value),error('mdemat:optimize:UnsupportedPolicy','Identity records must be scalar structs.');end
    data=struct();names=fieldnames(value);
    for k=1:numel(names)
        [data.(names{k}),runtime]=rootIdentityData(value.(names{k}));requiresPrototype=requiresPrototype||runtime;
    end
elseif iscell(value)
    data=cell(size(value));
    for k=1:numel(value),[data{k},runtime]=rootIdentityData(value{k});requiresPrototype=requiresPrototype||runtime;end
elseif isa(value,'function_handle')||isa(value,'decomposition')
    data=struct('RuntimeBindingKind',class(value));requiresPrototype=true;
else
    error('mdemat:optimize:UnsupportedPolicy','Unknown live objects cannot be stored as root method parameters.');
end
end
