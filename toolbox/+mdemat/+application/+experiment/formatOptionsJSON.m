function text=formatOptionsJSON(value,options)
%FORMATOPTIONSJSON Encode option data without flattening rectangular cells.
% Positive infinity is written as the exact Inf data token; declarations
% decide where that token is mathematically admissible when reading it.
arguments
    value
    options.prettyPrint (1,1) logical = false
end
assert(mdemat.utils.base.isPlainValue(value),'mdemat:experiment:ConfigurationData', ...
    'Only plain option data can be exported; native algorithm objects stay in MATLAB code.');
text=string(jsonencode(jsonData(value),PrettyPrint=options.prettyPrint));
end
function value=jsonData(value)
if isnumeric(value)
    assert(isreal(value)&&~any(isnan(value),'all')&&~any(value==-Inf,'all'), ...
        'mdemat:experiment:ConfigurationData','Options JSON supports real data and positive Inf, not NaN, complex data or negative infinity.');
    if any(isinf(value),'all')
        if isscalar(value),value="Inf";
        else
            parts=num2cell(value);value=jsonData(parts);
        end
    end
elseif iscell(value)
    assert(ismatrix(value),'mdemat:experiment:ConfigurationData', ...
        'Option cell arrays use at most two mathematical dimensions.');
    if ~isvector(value)&&~isempty(value)
        rows=cell(size(value,1),1);
        for row=1:size(value,1)
            rows{row}=cellfun(@jsonData,value(row,:),'UniformOutput',false);
        end
        value=rows;
    else
        value=cellfun(@jsonData,value,'UniformOutput',false);
    end
elseif isstruct(value)
    for index=1:numel(value)
        for key=fieldnames(value).',value(index).(key{1})=jsonData(value(index).(key{1}));end
    end
elseif isstring(value)
    assert(~any(ismissing(value),'all'),'mdemat:experiment:ConfigurationData','Missing strings are not configuration values.');
end
end
