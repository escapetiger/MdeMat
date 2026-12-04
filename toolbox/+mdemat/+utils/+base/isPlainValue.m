function yes = isPlainValue(value)
%ISPLAINVALUE Test a tree of native numeric, logical, text, cell and struct values.
%   This resource/category predicate is used for mathematical identity data.
%   It permits complex and nonfinite numeric values; numerical algorithms
%   separately validate their domain. Empty trees are valid. Callbacks and
%   other objects are rejected at any depth; no object is converted or run.
if isnumeric(value) || islogical(value) || ischar(value) || isstring(value)
    yes = true;
elseif iscell(value)
    yes = all(cellfun(@mdemat.utils.base.isPlainValue, value), 'all');
elseif isstruct(value)
    yes = all(cellfun(@mdemat.utils.base.isPlainValue, struct2cell(value)), 'all');
else
    yes = false;
end
end
