function [preview,description]=previewTable(value,maxRows,options)
%PREVIEWTABLE Bounded text-only UI view; original typed table is untouched.
%   Rows, columns and cell text are bounded before formatting. In particular,
%   a long string or a wide table cannot fill a desktop component implicitly.
%   These limits affect this preview only; exporters retain the original data.
arguments
    value table
    maxRows (1,1) double {mustBePositive,mustBeInteger,mustBeFinite} = 200
    options.maxColumns (1,1) double {mustBePositive,mustBeInteger,mustBeFinite} = 32
    options.maxCellCharacters (1,1) double {mustBeInteger,mustBeFinite,mustBeGreaterThanOrEqual(options.maxCellCharacters,4)} = 240
end
count=min(height(value),maxRows);columnCount=min(width(value),options.maxColumns);
names=value.Properties.VariableNames(1:columnCount);
preview=strings(count,numel(names));
for column=1:numel(names)
    data=value.(names{column});
    for row=1:count
        item=data(row,:);
        if isnumeric(item)||islogical(item)
            if numel(item)>16,preview(row,column)=sprintf('[%s %s]',strjoin(string(size(item)),'x'),class(item));
            else,preview(row,column)=string(mat2str(full(item),8));end
        elseif isstring(item)||ischar(item)||iscategorical(item)||isdatetime(item)||isduration(item)
            preview(row,column)=textPreview(item,options.maxCellCharacters);
        elseif iscell(item)
            sample=item(1:min(16,numel(item)));
            if all(cellfun(@(x)ischar(x)||isstring(x),sample),'all')
                preview(row,column)=textPreview(item,options.maxCellCharacters);
            else
                preview(row,column)="[cell]";
            end
        else
            preview(row,column)="["+string(class(item))+"]";
        end
        preview(row,column)=clip(preview(row,column),options.maxCellCharacters);
    end
end
description=sprintf('Showing %d / %d rows and %d / %d columns; the preview uses 8 significant digits. Exports retain the complete original table.', ...
    count,height(value),columnCount,width(value));
end

function text=textPreview(value,limit)
% Clip each piece before joining; joining first can materialize huge cells.
if ischar(value)
    if ~isvector(value)&&~isempty(value)
        text="["+join(string(size(value)),"x")+" char]";return;
    end
    sample=value(1:min(numel(value),limit));text=string(reshape(sample,1,[]));
    if numel(value)>limit,text=clip(text+"...",limit);end
    return;
end
text="";count=min(numel(value),16);
for index=1:count
    separator="";if index>1,separator=" | ";end
    remaining=limit-strlength(text)-strlength(separator);
    if remaining<=3,text=clip(text+"...",limit);return;end
    if iscell(value),piece=value{index};else,piece=value(index);end
    if ischar(piece)
        if ~isvector(piece)&&~isempty(piece)
            piece="["+join(string(size(piece)),"x")+" char]";
        else
            piece=string(reshape(piece(1:min(numel(piece),remaining+1)),1,[]));
        end
    elseif isstring(piece)
        if ~isscalar(piece)
            piece="["+join(string(size(piece)),"x")+" string]";
        elseif ismissing(piece)
            piece="<missing>";
        elseif strlength(piece)>remaining
            piece=extractBefore(piece,remaining+1)+"...";
        end
    else
        piece=string(piece);
    end
    text=text+separator+clip(piece,remaining);
    if strlength(text)>=limit,return;end
end
if numel(value)>count,text=clip(text+"...",limit);end
end

function text=clip(text,limit)
if strlength(text)>limit,text=extractBefore(text,limit-2)+"...";end
end
