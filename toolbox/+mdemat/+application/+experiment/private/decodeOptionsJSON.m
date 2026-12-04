function value=decodeOptionsJSON(text)
%DECODEOPTIONSJSON Decode data with unambiguous MATLAB field names.
% JSONDECODE alone silently accepts duplicate keys and can sanitize invalid
% identifiers. Neither is an acceptable implicit mathematical override.
text=char(text);objects=cell(0,1);index=1;depth=0;
while index<=numel(text)
    symbol=text(index);
    if symbol=='"'
        first=index;index=index+1;
        while index<=numel(text)
            if text(index)=='\',index=index+2;continue;end
            if text(index)=='"',break;end
            index=index+1;
        end
        assert(index<=numel(text),'mdemat:experiment:ConfigurationJSON','A JSON string is not closed.');
        last=index;index=index+1;next=index;
        while next<=numel(text)&&isspace(text(next)),next=next+1;end
        if next<=numel(text)&&text(next)==':'
            assert(~isempty(objects),'mdemat:experiment:ConfigurationJSON','A JSON key must belong to an object.');
            key=string(jsondecode(text(first:last)));
            assert(isscalar(key)&&isvarname(char(key)),'mdemat:experiment:ConfigurationKey', ...
                'Configuration key %s must be an exact MATLAB field name.',key);
            assert(~ismember(key,objects{end}),'mdemat:experiment:DuplicateOption', ...
                'Configuration key %s is repeated in one object.',key);
            objects{end}(end+1,1)=key;
        end
        continue;
    elseif symbol=='{'
        depth=depth+1;assert(depth<=64,'mdemat:experiment:ConfigurationJSON','Configuration nesting exceeds 64 levels.');
        objects{end+1,1}=strings(0,1);
    elseif symbol=='['
        depth=depth+1;assert(depth<=64,'mdemat:experiment:ConfigurationJSON','Configuration nesting exceeds 64 levels.');
    elseif symbol==']'
        depth=depth-1;
    elseif symbol=='}'
        depth=depth-1;
        assert(~isempty(objects),'mdemat:experiment:ConfigurationJSON','An unexpected JSON object boundary was found.');
        objects(end)=[];
    end
    index=index+1;
end
assert(isempty(objects),'mdemat:experiment:ConfigurationJSON','A JSON object is not closed.');
value=jsondecode(text);
end
