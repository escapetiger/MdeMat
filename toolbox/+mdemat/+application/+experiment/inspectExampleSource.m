function source=inspectExampleSource(file,options)
%INSPECTEXAMPLESOURCE Read a saved entrypoint's argument contract without running it.
%   Defaults are data: literals, empty struct/string arrays and bounded numeric
%   arithmetic only. Unknown expressions are reported, never evaluated.
arguments
    file (1,1) string
    options.force (1,1) logical = false
end
persistent paths signatures records
if isempty(paths),paths=strings(0,1);signatures=strings(0,1);records=cell(0,1);end
source=blankSource(file);
if ~isfile(file),source.Diagnostics="Example source file is missing: "+file;return;end
[directory,stem]=fileparts(file);defaultFile=fullfile(directory,stem+".options.json");
dataInfo=dir(defaultFile);match=find(paths==file,1);
bytes=readBytes(file);dataBytes=uint8([]);
if ~isempty(dataInfo)
    source.DefaultFile=defaultFile;
    if dataInfo.bytes>1024^2,source.Diagnostics="Default options exceed 1 MiB: "+defaultFile;return;end
    dataBytes=readBytes(defaultFile);source.DefaultSHA256=digest(dataBytes);
end
signature=digest([reshape(bytes,1,[]),uint8(0),reshape(dataBytes,1,[])]);
% Every call checks content. A forced retry also rechecks a cached analyzer
% failure; valid unchanged contracts need no repeated syntax analysis.
if ~isempty(match)&&signatures(match)==signature&&(~options.force||records{match}.Valid)
    source=records{match};return;
end
source.SHA256=digest(bytes);
text=native2unicode(reshape(bytes,1,[]),'UTF-8');
if ~isempty(text)&&double(text(1))==65279,text=text(2:end);end
try
    analysis=codeIssues(file,CodeAnalyzerConfiguration="factory");issues=analysis.Issues;
    errors=issues(strcmpi(string(issues.Severity),"error"),:);
    if ~isempty(errors)
        source.Diagnostics="The source has syntax errors; its old parameter contract cannot be used: "+join(string(errors.Description),"; ");
    else
        source=parseContract(source,text);
        if isempty(source.Diagnostics)&&~isempty(dataInfo),source=readDefaults(source,dataBytes);end
        if contains(text,"mdemat.application.experiment.resolveOptions")
            if isempty(dataInfo)
                source.Diagnostics(end+1,1)="The entry default options file is missing: "+defaultFile;
            else
                incomplete=source.Parameters(~[source.Parameters.Positional]&~[source.Parameters.HasDefault]);
                if ~isempty(incomplete)
                    source.Diagnostics(end+1,1)="The default options file omits declared options: "+join(string({incomplete.Name}),", ");
                end
            end
        end
    end
catch failure
    source.Diagnostics="The source contract could not be read safely: "+string(failure.identifier)+" "+string(failure.message);
end
source.Valid=isempty(source.Diagnostics);
source.SchemaSHA256=digest(unicode2native(jsonencode(source.Parameters),'UTF-8'));
if isempty(match)
    paths(end+1,1)=file;signatures(end+1,1)=signature;records{end+1,1}=source;
else
    signatures(match)=signature;records{match}=source;
end
if numel(paths)>128
    paths=paths(end-127:end);signatures=signatures(end-127:end);
    records=records(end-127:end);
end
end

function source=blankSource(file)
source=struct('Path',file,'SHA256',"",'SchemaSHA256',"",'Function',"", ...
    'DefaultFile',"",'DefaultSHA256',"", ...
    'Valid',false,'Diagnostics',strings(0,1),'Parameters',repmat(blankParameter(),1,0));
end

function parameter=blankParameter()
parameter=struct('Name',"",'Declaration',"",'Type',"",'Dimensions',"", ...
    'Shape',"any",'Validators',"",'Positional',false,'Required',false, ...
    'HasDefault',false,'DefaultText',"",'DefaultSupported',false,'Default',[], ...
    'Choices',[],'Integer',false,'Minimum',[],'Maximum',[], ...
    'ExclusiveMinimum',false,'ExclusiveMaximum',false,'AllowEmpty',false);
end

function source=readDefaults(source,bytes)
% Defaults are portable data, validated by the same primitive contract as
% merged CLI/file options. Reading them never invokes the experiment.
text=native2unicode(reshape(bytes,1,[]),'UTF-8');
if ~isempty(text)&&double(text(1))==65279,text=text(2:end);end
raw=decodeOptionsJSON(text);
assert(isstruct(raw)&&isscalar(raw),'mdemat:experiment:DefaultOptions', ...
    'The default options file must contain one flat JSON object.');
values=mdemat.application.experiment.validateOptions(raw,source.Parameters);
for index=1:numel(source.Parameters)
    item=source.Parameters(index);key=char(item.Name);
    if ~isfield(values,key),continue;end
    item.HasDefault=true;item.DefaultSupported=true;item.Default=values.(key);
    item.DefaultText=string(jsonencode(raw.(key)));item.Required=false;
    item.AllowEmpty=isempty(item.Default);
    source.Parameters(index)=item;
end
end

function source=parseContract(source,text)
lines=splitlines(string(text));clean=strings(size(lines));blockComment=false;
for index=1:numel(lines)
    line=strtrim(lines(index));
    if line=="%{",blockComment=true;continue;end
    if line=="%}",blockComment=false;continue;end
    if ~blockComment,clean(index)=stripComment(char(lines(index)));end
end
header=find(startsWith(strtrim(clean),"function "),1);
if isempty(header),source.Diagnostics="The entry must be a function with an arguments declaration.";return;end
declaration=char(strtrim(clean(header)));
token=regexp(declaration,'^function\s+(?:(?:\[[^\]]*\]|\w+)\s*=\s*)?(\w+)\s*\(','tokens','once');
if isempty(token),source.Diagnostics="The entry function declaration could not be parsed safely.";return;end
source.Function=string(token{1});[~,stem]=fileparts(source.Path);
if source.Function~=stem,source.Diagnostics="The function name does not match the source filename.";return;end
first=find(~cellfun(@isempty,regexp(cellstr(clean),'^\s*arguments\s*$','once')),1);
if isempty(first),source.Diagnostics="The entry requires a supported input arguments block.";return;end
last=find(strtrim(clean(first+1:end))=="end",1)+first;
if isempty(last),source.Diagnostics="The arguments block is not closed.";return;end
pending="";
for index=first+1:last-1
    line=strtrim(clean(index));if strlength(line)==0,continue;end
    continued=endsWith(line,"...");if continued,line=extractBefore(line,strlength(line)-2);end
    pending=pending+" "+line;if continued,continue;end
    pending=strtrim(pending);
    [parameter,reason]=parseDeclaration(char(pending));pending="";
    if strlength(reason)>0,source.Diagnostics(end+1,1)=reason;continue;end
    source.Parameters(end+1)=parameter;
end
if strlength(strtrim(pending))>0,source.Diagnostics(end+1,1)="Incomplete multiline parameter declaration.";end
names=string({source.Parameters.Name});
if numel(unique(names))~=numel(names),source.Diagnostics(end+1,1)="The arguments block contains duplicate parameter names.";end
end

function [parameter,reason]=parseDeclaration(line)
parameter=blankParameter();parameter.Declaration=string(line);reason="";
token=regexp(line,'^([A-Za-z]\w*(?:\.[A-Za-z]\w*)?)\s*(.*)$','tokens','once');
if isempty(token),reason="Unsupported parameter declaration: "+line;return;end
qualified=string(token{1});parts=split(qualified,'.');parameter.Name=parts(end);
parameter.Positional=numel(parts)==1;rest=strtrim(token{2});
if startsWith(rest,'(')
    close=balancedClose(rest,'(',')');
    if close==0,reason="Parameter dimensions are not closed: "+parameter.Name;return;end
    parameter.Dimensions=string(rest(2:close-1));rest=strtrim(rest(close+1:end));
    dims=regexprep(char(parameter.Dimensions),'\s+','');
    switch dims
        case '1,1',parameter.Shape="scalar";
        case '1,:',parameter.Shape="row";
        case '1,2',parameter.Shape="pair";
        otherwise
            % General native matrix contracts stay explicit in Dimensions.
            % Their JSON representation is validated by validateOptions.
            if isempty(regexp(dims,'^(?:\d+|:),(?:\d+|:)$','once'))
                reason="The GUI does not support these parameter dimensions: "+parameter.Name+" ("+parameter.Dimensions+")";return;
            end
    end
end
type=regexp(rest,'^([A-Za-z]\w*(?:\.[A-Za-z]\w*)*)\>\s*(.*)$','tokens','once');
if ~isempty(type),parameter.Type=string(type{1});rest=strtrim(type{2});end
if startsWith(rest,'{')
    close=balancedClose(rest,'{','}');
    if close==0,reason="Parameter validators are not closed: "+parameter.Name;return;end
    parameter.Validators=string(rest(2:close-1));rest=strtrim(rest(close+1:end));
end
if startsWith(rest,'=')
    parameter.HasDefault=true;expression=strtrim(rest(2:end));
    if endsWith(expression,';'),expression=strtrim(expression(1:end-1));end
    parameter.DefaultText=string(expression);
    [value,supported]=literalValue(expression);parameter.Default=value;parameter.DefaultSupported=supported;
    if ~supported,reason="The default is not a supported data literal: "+parameter.Name+" = "+parameter.DefaultText;return;end
elseif ~isempty(rest)
    reason="The parameter declaration suffix could not be parsed safely: "+parameter.Name;return;
else
    parameter.DefaultSupported=true;
end
parameter.Required=parameter.Positional&&~parameter.HasDefault;
if parameter.HasDefault
    if parameter.Type=="string"&&(ischar(parameter.Default)||isstring(parameter.Default)||isempty(parameter.Default))
        parameter.Default=string(parameter.Default);
    elseif parameter.Type=="double"&&isnumeric(parameter.Default)
        parameter.Default=double(parameter.Default);
    elseif parameter.Type=="logical"&&(isnumeric(parameter.Default)||islogical(parameter.Default))
        parameter.Default=logical(parameter.Default);
    end
end
if parameter.Type==""&&parameter.HasDefault&&~isempty(parameter.Default)
    if isstring(parameter.Default)||ischar(parameter.Default)
        parameter.Type="string";
    elseif islogical(parameter.Default)
        parameter.Type="logical";
    elseif isstruct(parameter.Default)
        parameter.Type="struct";
    elseif isnumeric(parameter.Default)
        parameter.Type="double";
    end
end
if parameter.Shape=="any"
    if contains(parameter.Validators,"mustBeScalarOrEmpty"),parameter.Shape="scalar";end
end
parameter.AllowEmpty=parameter.HasDefault&&isempty(parameter.Default);
parameter.Integer=contains(parameter.Validators,"mustBeInteger");
if contains(parameter.Validators,"mustBeNonnegative"),parameter.Minimum=0;
elseif contains(parameter.Validators,"mustBePositive"),parameter.Minimum=0;parameter.ExclusiveMinimum=true;end
parameter=readBounds(parameter,qualified);
member=regexp(char(parameter.Validators), ...
    ['mustBeMember\(\s*',regexptranslate('escape',char(qualified)),'\s*,\s*(.*?)\)'],'tokens','once');
if ~isempty(member)
    [choices,supported]=literalValue(member{1});
    if supported,parameter.Choices=choices;
    else,reason="The allowed parameter choices could not be read safely: "+parameter.Name;end
end
end

function parameter=readBounds(parameter,qualified)
names={'mustBeGreaterThanOrEqual','mustBeGreaterThan','mustBeLessThanOrEqual','mustBeLessThan'};
for index=1:numel(names)
    token=regexp(char(parameter.Validators),[names{index},'\(\s*', ...
        regexptranslate('escape',char(qualified)),'\s*,\s*([^)]*)\)'],'tokens','once');
    if isempty(token),continue;end
    [value,ok]=literalValue(token{1});if ~ok||~isnumeric(value)||~isscalar(value),continue;end
    if index<=2
        if isempty(parameter.Minimum)||value>parameter.Minimum
            parameter.Minimum=value;parameter.ExclusiveMinimum=index==2;
        elseif value==parameter.Minimum
            parameter.ExclusiveMinimum=parameter.ExclusiveMinimum||index==2;
        end
    else
        if isempty(parameter.Maximum)||value<parameter.Maximum
            parameter.Maximum=value;parameter.ExclusiveMaximum=index==4;
        elseif value==parameter.Maximum
            parameter.ExclusiveMaximum=parameter.ExclusiveMaximum||index==4;
        end
    end
end
end

function [value,supported]=literalValue(text)
text=strtrim(char(text));supported=true;value=[];
if strcmp(text,'[]'),return;end
if strcmp(text,'true'),value=true;return;end
if strcmp(text,'false'),value=false;return;end
if ~isempty(regexp(text,'^struct\(\s*\)$','once')),value=struct();return;end
if ~isempty(regexp(text,'^strings\(\s*1\s*,\s*0\s*\)$','once')),value=strings(1,0);return;end
if numel(text)>=2&&text(1)=='"'&&text(end)=='"'
    inner=text(2:end-1);
    if ~isempty(regexp(inner,'(?<!")"(?!")','once')),supported=false;return;end
    value=string(strrep(inner,'""','"'));return;
end
if numel(text)>=2&&text(1)==''''&&text(end)==''''
    inner=text(2:end-1);
    if ~isempty(regexp(inner,'(?<!'')''(?!'')','once')),supported=false;return;end
    value=strrep(inner,'''''','''');return;
end
if startsWith(text,'[')&&endsWith(text,']')
    inner=strtrim(text(2:end-1));
    if contains(inner,'"')
        tokens=regexp(inner,'"(?:[^"]|"")*"','match');remaining=regexprep(inner,'"(?:[^"]|"")*"','');
        if isempty(tokens)||~isempty(regexprep(remaining,'[\s,]','')),supported=false;return;end
        value=strings(1,numel(tokens));
        for index=1:numel(tokens),[value(index),supported]=literalValue(tokens{index});if ~supported,return;end;end
    else
        rows=strsplit(inner,';');values=cell(size(rows));
        for index=1:numel(rows)
            tokens=regexp(strtrim(rows{index}),'[\s,]+','split');values{index}=zeros(1,numel(tokens));
            for column=1:numel(tokens)
                [entry,ok]=numberOrRange(tokens{column});
                if ~ok||~isscalar(entry),supported=false;return;end
                values{index}(column)=entry;
            end
        end
        if numel(unique(cellfun(@numel,values)))~=1,supported=false;return;end
        value=vertcat(values{:});
    end
    return;
end
[value,supported]=numberOrRange(text);
end

function [value,ok]=numberOrRange(text)
value=[];ok=false;pieces=strsplit(strtrim(text),':');
if numel(pieces)>1
    if numel(pieces)>3,return;end
    numbers=zeros(1,numel(pieces));
    for index=1:numel(pieces),[numbers(index),valid]=numericExpression(pieces{index});if ~valid,return;end;end
    if numel(numbers)==2,start=numbers(1);step=1;last=numbers(2);
    else,start=numbers(1);step=numbers(2);last=numbers(3);end
    if ~all(isfinite(numbers))||step==0||max(0,(last-start)/step)>10000,return;end
    value=start:step:last;ok=true;return;
end
[value,ok]=numericExpression(text);
end

function [value,ok]=numericExpression(text)
% A bounded numeric grammar, not MATLAB evaluation or a function resolver.
text=regexprep(strtrim(text),'\s+','');position=1;steps=0;value=[];ok=false;
if isempty(text)||numel(text)>256||count(string(text),"^")>1|| ...
        isempty(regexp(text,'^[0-9eE.+*/^()\-]+$','once')),return;end
try,value=sumExpression();ok=position>numel(text)&&isreal(value)&&isscalar(value)&&isfinite(value);
catch,ok=false;value=[];end
    function value=sumExpression()
        value=product();
        while position<=numel(text)&&ismember(text(position),'+-')
            op=text(position);position=position+1;right=product();
            if op=='+',value=value+right;else,value=value-right;end
        end
    end
    function value=product()
        value=unaryExpression();
        while position<=numel(text)&&ismember(text(position),'*/')
            op=text(position);position=position+1;right=unaryExpression();
            if op=='*',value=value*right;else,value=value/right;end
        end
    end
    function value=powerExpression()
        value=atom();
        if position<=numel(text)&&text(position)=='^',position=position+1;value=value^unaryExpression();end
    end
    function value=unaryExpression()
        if position<=numel(text)&&text(position)=='+'
            position=position+1;value=unaryExpression();
        elseif position<=numel(text)&&text(position)=='-'
            position=position+1;value=-unaryExpression();
        else
            value=powerExpression();
        end
    end
    function value=atom()
        steps=steps+1;if steps>64,error('mdemat:experiment:LiteralLimit','Numeric literal is too complex.');end
        if position<=numel(text)&&text(position)=='('
            position=position+1;value=sumExpression();
            if position>numel(text)||text(position)~=')',error('mdemat:experiment:LiteralSyntax','Unclosed numeric literal.');end
            position=position+1;
        else
            token=regexp(text(position:end),'^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+\-]?\d+)?','match','once');
            if isempty(token),error('mdemat:experiment:LiteralSyntax','Expected a numeric literal.');end
            value=str2double(token);position=position+numel(token);
        end
    end
end

function close=balancedClose(text,left,right)
depth=0;quote=char(0);close=0;index=1;
while index<=numel(text)
    token=text(index);
    if quote~=0
        if token==quote
            if index<numel(text)&&text(index+1)==quote,index=index+1;else,quote=char(0);end
        end
    elseif token=='"'||token==''''
        quote=token;
    elseif token==left,depth=depth+1;
    elseif token==right
        depth=depth-1;if depth==0,close=index;return;end
    end
    index=index+1;
end
end

function output=stripComment(text)
quote=char(0);index=1;last=numel(text);
while index<=numel(text)
    token=text(index);
    if quote~=0
        if token==quote
            if index<numel(text)&&text(index+1)==quote,index=index+1;else,quote=char(0);end
        end
    elseif token=='"'||token==''''
        quote=token;
    elseif token=='%',last=index-1;break;
    end
    index=index+1;
end
output=string(text(1:last));
end

function value=readBytes(file)
stream=fopen(file,'rb');assert(stream>=0,'mdemat:experiment:SourceRead','Cannot read source %s.',file);
guard=onCleanup(@()fclose(stream)); %#ok<NASGU>
value=fread(stream,Inf,'*uint8');
end

function value=digest(bytes)
algorithm=java.security.MessageDigest.getInstance('SHA-256');algorithm.update(uint8(bytes));
value=string(reshape(lower(dec2hex(typecast(algorithm.digest(),'uint8'),2)).',1,[]));
end
