function yes=femPlainValues(value)
%FEMPLAINVALUES Mathematical identities contain data, never executable owners.
allowed={'double','single','logical','char','string','int8','uint8','int16','uint16','int32','uint32','int64','uint64'};
if ismember(class(value),allowed)
    yes=true;
elseif iscell(value)
    yes=all(cellfun(@femPlainValues,value),'all');
elseif isstruct(value)
    yes=all(cellfun(@femPlainValues,struct2cell(value)),'all');
else
    yes=false;
end
end
