function assertCompatibleModes(fine,coarse)
%ASSERTCOMPATIBLEMODES Check nested modal identities before zero padding.
%   Only the retained degree/order is discarded. Physical temperature,
%   basis normalization, coordinate convention and function definitions stay.
if ~strcmp(class(fine),class(coarse))
    incompatible();
end
if isempty(fine) || isempty(coarse)
    if isempty(fine) && isempty(coarse), return; end
    incompatible();
end
left=mdemat.data.function.describeRepresentation(fine.Basis);
right=mdemat.data.function.describeRepresentation(coarse.Basis);
if ~isequaln(withoutDegree(left),withoutDegree(right)), incompatible(); end
end
function incompatible()
error('mdemat:execution:assessState:ComponentBasis', ...
    'Mode padding requires matching bases, physical scales and normalization.');
end

function value = withoutDegree(value)
if isstruct(value)
    if isscalar(value) && isfield(value,'type') && ...
            strcmp(value.type,'basis.maxwell-hermite') && isfield(value,'data')
        % This physical family fixes M_T and normalized Hermite scaling;
        % order changes only the retained mode set, never temperature/dimension.
        value.data = rmfield(value.data,'order');
    end
    if isfield(value, 'degree'), value = rmfield(value, 'degree'); end
    names = fieldnames(value);
    for element = 1:numel(value)
        for index = 1:numel(names)
            value(element).(names{index}) = withoutDegree(value(element).(names{index}));
        end
    end
elseif iscell(value)
    for index = 1:numel(value), value{index} = withoutDegree(value{index}); end
end
end
