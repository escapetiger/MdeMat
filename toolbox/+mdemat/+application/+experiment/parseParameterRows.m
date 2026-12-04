function parameters=parseParameterRows(definition,rows)
%PARSEPARAMETERROWS Decode deliberately supplied Name/Value/Source rows.
% Every supplied row represents an explicit edit. Callers pass only edited
% rows; the descriptive Source column never decides whether a key is present.
% Empty arrays are ordinary explicit values, not instructions to inherit.
parameters=struct();
assert(iscell(rows)&&size(rows,2)==3,'mdemat:experiment:ParameterRows','Options rows require Name, Value and Source columns.');
keys=string(rows(:,1));
assert(numel(unique(keys))==numel(keys),'mdemat:experiment:ParameterRows','Options rows must have distinct declared keys.');
for index=1:size(rows,1)
    key=string(rows{index,1});position=find(string({definition.Parameters.Name})==key,1);
    if isempty(position),error('mdemat:experiment:ParameterRows','Unknown parameter %s.',key);end
    item=definition.Parameters(position);text=string(rows{index,2});
    if ~isscalar(text),error('mdemat:experiment:ParameterRows','Parameter %s requires one value or a JSON array.',key);end
    if item.Kind=="string"
        if item.AllowEmpty&&strtrim(text)=="[]"
            if isfield(item,'NativeType')&&item.NativeType=="",value=[];else,value=strings(1,0);end
        elseif item.Shape=="row"
            try
                value=string(decodeOptionsJSON(char(text)));
            catch
                error('mdemat:experiment:ParameterRows','Use a JSON array for the text vector %s.',key);
            end
        elseif item.Shape=="scalar"
            value=text;
        elseif startsWith(strtrim(text),["[",""""])
            try,value=string(decodeOptionsJSON(char(text)));
            catch,error('mdemat:experiment:ParameterRows','Use text or a JSON string array for option %s.',key);end
        else
            value=text;
        end
    else
        try
            value=decodeOptionsJSON(char(text));
        catch
            error('mdemat:experiment:ParameterRows','Enter a JSON number, true/false or an array for parameter %s.',key);
        end
    end
    if item.Kind=="empty"&&~isempty(value)
        error('mdemat:experiment:ParameterRows','Option %s accepts only [] in the GUI; construct custom mathematical objects in MATLAB code.',key);
    end
    % JSON has no row/column distinction. Restore only the vector shape
    % declared by the public argument; invalid matrices still reach validation.
    if ismember(item.Shape,["row","pair"])&&(isnumeric(value)||islogical(value)||isstring(value))&& ...
            (isvector(value)||isempty(value))
        value=reshape(value,1,[]);
    end
    parameters.(key)=value;
end
end
