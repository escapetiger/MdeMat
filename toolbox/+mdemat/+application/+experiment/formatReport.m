function lines=formatReport(value,path,options)
%FORMATREPORT Expand nested report values without inspecting scientific objects.
%   Arrays, physical lines and total characters have explicit bounds. Text
%   is clipped before joining/splitting, so a single large string cannot
%   bypass the line budget. Exact values remain available to the exporter.
%   No State properties are read.
arguments
    value
    path (1,1) string = "Report"
    options.maxLines (1,1) double {mustBePositive,mustBeInteger} = 2000
    options.maxCharacters (1,1) double {mustBePositive,mustBeInteger,mustBeFinite} = 48000
end
capacity=min(options.maxLines,options.maxCharacters+1);
lines=strings(capacity,1);count=0;characters=0;limited=false;
visit(value,path,0);lines=lines(1:count);
if limited,lines=limitNotice(lines,options.maxLines,options.maxCharacters);end
    function visit(item,name,depth)
        if limited,return;end
        if depth>20,put(name+": ... nesting preview limit");return;end
        if isstruct(item)
            if isempty(item),put(name+" = struct([])");return;end
            fields=fieldnames(item);
            if isempty(fields),put(name+" = struct()");return;end
            for index=1:min(numel(item),100)
                prefix=name;if numel(item)>1,prefix=prefix+"("+index+")";end
                for field=fields.'
                    visit(item(index).(field{1}),prefix+"."+field{1},depth+1);
                    if limited,return;end
                end
            end
            if numel(item)>100,put(name+": ... only the first 100 records are shown");end
        elseif iscell(item)
            if isempty(item),put(name+" = {}");end
            for index=1:min(numel(item),100)
                visit(item{index},name+"{"+index+"}",depth+1);
                if limited,return;end
            end
            if numel(item)>100,put(name+": ... only the first 100 cells are shown");end
        elseif isnumeric(item)||islogical(item)
            if numel(item)<=256&&ismatrix(item),text=string(mat2str(full(item),17));
            else,text="["+join(string(size(item))," × ")+" "+class(item)+"]; array preview limited to 256 elements";end
            put(name+" = "+text);
        elseif isstring(item)||ischar(item)
            put(name+" = "+textPreview(item));
        elseif istable(item)
            [view,description]=mdemat.application.experiment.previewTable(item,30);
            put(name+": "+description);
            names=item.Properties.VariableNames(1:size(view,2));put(join(string(names)," | "));
            for row=1:size(view,1)
                put(join(view(row,:)," | "));
                if limited,return;end
            end
        else
            put(name+" = ["+class(item)+"; object internals are not inspected]");
        end
    end
    function put(text)
        remaining=options.maxCharacters-characters-double(count>0);
        if limited||count>=options.maxLines||remaining<=0,limited=true;return;end
        if strlength(text)>remaining,text=extractBefore(text,remaining+1);limited=true;end
        parts=splitlines(text); % TEXT is bounded before materializing lines.
        for position=1:numel(parts)
            cost=strlength(parts(position))+double(count>0);
            if count>=options.maxLines||characters+cost>options.maxCharacters
                limited=true;return;
            end
            count=count+1;lines(count)=parts(position);characters=characters+cost;
        end
    end
end

function text=textPreview(value)
% At most 2048 text characters are materialized for one leaf value.
limit=2048;omitted=false;text="";
if ischar(value)
    if ~isvector(value)&&~isempty(value)
        text="["+join(string(size(value))," × ")+" char]";return;
    end
    sample=value(1:min(numel(value),limit));text=string(reshape(sample,1,[]));
    omitted=numel(value)>limit;
else
    for index=1:min(numel(value),100)
        separator="";if index>1,separator=string(newline);end
        remaining=limit-strlength(text)-strlength(separator);
        if remaining<=0,omitted=true;break;end
        piece=value(index);
        if ismissing(piece),piece="<missing>";end
        if strlength(piece)>remaining,piece=extractBefore(piece,remaining+1);omitted=true;end
        text=text+separator+piece;
        if omitted,break;end
    end
    omitted=omitted||numel(value)>100;
end
if omitted,text=text+"... [text preview truncated]";end
end

function lines=limitNotice(lines,maxLines,maxCharacters)
notice="... Display truncated; exported reports retain complete value data.";
if strlength(notice)>maxCharacters,notice=extractBefore(notice,maxCharacters+1);end
% Trim only already-bounded display text; never revisit the source record.
characters=sum(strlength(lines))+max(0,numel(lines)-1);
while ~isempty(lines)&&characters+strlength(notice)+1>maxCharacters
    excess=characters+strlength(notice)+1-maxCharacters;
    last=strlength(lines(end));
    if last>excess,lines(end)=extractBefore(lines(end),last-excess+1);
    else,lines(end)=[];end
    characters=sum(strlength(lines))+max(0,numel(lines)-1);
end
if isempty(lines),lines=notice;
elseif numel(lines)<maxLines,lines(end+1)=notice;
else,lines(end)=lines(end)+notice;end
end
