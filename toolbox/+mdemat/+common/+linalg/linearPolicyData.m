function [data,requiresPrototype]=linearPolicyData(value)
%LINEARPOLICYDATA Pure-value identity of controls and runtime binding roles.
% Numeric values retain their types/shapes. A function or decomposition is
% represented only by its role kind, never executable code or native factors.
% A reader must obtain these bindings from an explicit trusted prototype.
requiresPrototype=false;
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    data=value;
elseif isstruct(value)
    data=value;names=fieldnames(value);
    for j=1:numel(value)
        for k=1:numel(names)
            [data(j).(names{k}),runtime]=mdemat.common.linalg.linearPolicyData(value(j).(names{k}));
            requiresPrototype=requiresPrototype||runtime;
        end
    end
elseif iscell(value)
    data=cell(size(value));
    for k=1:numel(value)
        [data{k},runtime]=mdemat.common.linalg.linearPolicyData(value{k});requiresPrototype=requiresPrototype||runtime;
    end
elseif isa(value,'function_handle')||isa(value,'decomposition')
    data=struct('RuntimeBindingKind',class(value));requiresPrototype=true;
else
    error('mdemat:linalg:UnsupportedPolicy','Only numerical controls or explicitly rebound inverse roles are supported.');
end
end
