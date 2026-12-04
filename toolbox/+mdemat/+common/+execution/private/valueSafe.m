function yes = valueSafe(value)
%VALUESAFE Conservative primitive-value check; owners certify other carriers.
if isnumeric(value)||islogical(value)||ischar(value)||isstring(value)
    yes=true;
elseif iscell(value)
    yes=all(cellfun(@valueSafe,value),'all');
elseif isstruct(value)
    yes=all(cellfun(@valueSafe,struct2cell(value)),'all');
else
    yes=false;
end
end
