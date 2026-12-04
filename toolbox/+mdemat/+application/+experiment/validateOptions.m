function values=validateOptions(values,parameters,requireAll)
%VALIDATEOPTIONS Validate plain/default or native options against declarations.
% Numeric [] is an ordinary value, not evidence that an option was omitted.
% This function interprets supported data constraints; it never evals source.
arguments
    values (1,1) struct
    parameters struct
    requireAll (1,1) logical = false
end
names=string({parameters.Name});unknown=setdiff(string(fieldnames(values)),names);
assert(isempty(unknown),'mdemat:experiment:UnknownParameter', ...
    'Unknown option(s): %s.',join(unknown,', '));
for p=reshape(parameters,1,[])
    name=char(p.Name);
    if ~isfield(values,name)
        if requireAll&&isfield(p,'Required')&&p.Required
            error('mdemat:experiment:MissingParameter','Required option %s must be supplied.',name);
        end
        continue;
    end
    values.(name)=normalize(values.(name),p);
end
end

function value=normalize(value,p)
name=string(p.Name);type="";if isfield(p,'Type'),type=string(p.Type);end
if strlength(type)==0&&isfield(p,'Kind'),type=string(p.Kind);end
validators="";if isfield(p,'Validators'),validators=string(p.Validators);end
switch type
    case {"double","single"}
        value=infiniteTokens(value,name,~contains(validators,'mustBeFinite'));
        require(isnumeric(value)&&~any(isnan(value),'all'),name,'numeric data without NaN');
        ordered=contains(validators,'mustBePositive')||contains(validators,'mustBeNonnegative')|| ...
            contains(validators,'mustBeNegative')||contains(validators,'mustBeInteger')|| ...
            isfield(p,'Minimum')&&~isempty(p.Minimum)||isfield(p,'Maximum')&&~isempty(p.Maximum);
        if contains(validators,'mustBeReal')||ordered,require(isreal(value),name,'real numeric data');end
        if contains(validators,'mustBeFinite'),require(all(isfinite(value),'all'),name,'finite numbers');end
        if type=="double",value=double(value);else,value=single(value);end
    case "logical"
        require(islogical(value),name,'JSON true/false data');
    case {"string","char"}
        if ischar(value)||iscellstr(value),value=string(value);end %#ok<ISCLSTR>
        if isempty(value)&&isnumeric(value),value=strings(1,0);end
        require(isstring(value)&&~any(ismissing(value),'all'),name,'text without missing values');
        if type=="char"
            require(isscalar(value),name,'one text value');value=char(value);
        end
    case "cell"
        if isnumeric(value)&&isempty(value),value={};end
        require(iscell(value),name,'a cell array');
        % JSON arrays of rows can decode as a column of cell rows. Their
        % declared cell semantics retain the written two-dimensional layout.
        if iscolumn(value)&&~isempty(value)&&all(cellfun(@iscell,value))
            rows=cellfun(@(row)reshape(row,1,[]),value,'UniformOutput',false);
            widths=cellfun(@numel,rows);
            require(all(widths==widths(1)),name,'rectangular cell rows');value=vertcat(rows{:});
        end
    case "struct"
        require(isstruct(value),name,'a JSON object or declared record array');
    case {"", "empty"}
        if name=="integrator"&&(ischar(value)||iscellstr(value)),value=string(value);end %#ok<ISCLSTR>
        % Untyped native method arguments retain concrete algorithm objects.
        % File/GUI paths enforce plain data before reaching this function.
    otherwise
        require(isa(value,char(type)),name,"a value of type "+type);
end
if contains(validators,'mustBeNonempty'),require(~isempty(value),name,'a nonempty value');end
if contains(validators,'mustBeScalarOrEmpty'),require(isempty(value)||isscalar(value),name,'a scalar or []');end
if contains(validators,'mustBeTextScalar'),require(isscalar(string(value)),name,'one text value');end
if contains(validators,'mustBeFunctionHandle'),require(isa(value,'function_handle'),name,'a function handle');end
if contains(validators,'mdemat.utils.analyze.mustBeProgressSource')
    mdemat.utils.analyze.mustBeProgressSource(value);
end
if isfield(p,'Dimensions')&&strlength(string(p.Dimensions))>0
    dimensions=split(regexprep(string(p.Dimensions),'\s+',''),',');
    if numel(dimensions)==2&&dimensions(1)=="1"&&dimensions(2)==":"
        require(isvector(value)||isempty(value),name,'a row vector');value=reshape(value,1,[]);
    elseif all(~cellfun('isempty',regexp(cellstr(dimensions),'^(\d+|:)$','once')))
        if numel(dimensions)==2&&any(dimensions=="1")&&all(dimensions~=":")
            count=prod(str2double(dimensions));
            require((isvector(value)||isempty(value))&&numel(value)==count,name,'the declared vector length');
            value=reshape(value,reshape(str2double(dimensions),1,[]));
        end
        for axis=1:numel(dimensions)
            if dimensions(axis)==":",continue;end
            require(size(value,axis)==str2double(dimensions(axis)),name,"shape ("+join(dimensions,',')+")");
        end
        require(ndims(value)<=max(2,numel(dimensions)),name,'the declared array rank');
    end
end
if isnumeric(value)
    if contains(validators,'mustBeInteger')||(isfield(p,'Integer')&&p.Integer)
        require(all(value==fix(value),'all'),name,'integers');
    end
    if contains(validators,'mustBePositive'),require(all(value>0,'all'),name,'positive values');end
    if contains(validators,'mustBeNonnegative'),require(all(value>=0,'all'),name,'nonnegative values');end
    if contains(validators,'mustBeNegative'),require(all(value<0,'all'),name,'negative values');end
    if contains(validators,'mustBeNonzero'),require(all(value~=0,'all'),name,'nonzero values');end
    if isfield(p,'Minimum')&&~isempty(p.Minimum)
        valid=value>=p.Minimum;if p.ExclusiveMinimum,valid=value>p.Minimum;end
        require(all(valid,'all'),name,'values within its lower bound');
    end
    if isfield(p,'Maximum')&&~isempty(p.Maximum)
        valid=value<=p.Maximum;if p.ExclusiveMaximum,valid=value<p.Maximum;end
        require(all(valid,'all'),name,'values within its upper bound');
    end
end
if isfield(p,'Choices')&&~isempty(p.Choices)
    require(all(ismember(value,p.Choices),'all'),name,"one of "+join(string(p.Choices),', '));
end
end

function value=infiniteTokens(value,name,allowed)
if ischar(value)||isstring(value)||iscell(value)
    if isnumeric(value),return;end
    if iscell(value)
        converted=cell(size(value));
        for k=1:numel(value),converted{k}=infiniteTokens(value{k},name,allowed);end
        if all(cellfun(@(item)isnumeric(item)&&isscalar(item),converted),'all')
            value=cell2mat(converted);return;
        end
        % Numeric JSON matrices can be represented by arrays of numeric rows.
        if iscolumn(converted)&&all(cellfun(@(item)isnumeric(item)&&isvector(item),converted))
            widths=cellfun(@numel,converted);
            if all(widths==widths(1))
                rows=cellfun(@(row)reshape(row,1,[]),converted,'UniformOutput',false);
                value=vertcat(rows{:});return;
            end
        end
        require(false,name,'numeric data; only the exact Inf token represents infinity');
    end
    text=string(value);require(allowed&&all(text=="Inf",'all'),name,'numeric data or the permitted exact Inf token');
    value=Inf(size(text));
end
end

function require(valid,name,description)
if ~valid,error('mdemat:experiment:InvalidParameter','Option %s requires %s.',name,description);end
end
