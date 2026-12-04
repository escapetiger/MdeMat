function [values,info]=resolveOptionsFromSource(source,provided,previous)
%RESOLVEOPTIONSFROMSOURCE Resolve a trusted observed contract for an idle draft.
% Public run/CLI entrypoints always supply a freshly inspected source and no
% previous record. Only the GUI may reuse its already-reviewed file patch;
% source watching and full run validation independently recheck file bytes.
if nargin<3,previous=struct();end
assert(source.Valid,'mdemat:experiment:SourceContract', ...
    'The options contract is unavailable: %s',join(source.Diagnostics,newline));
parameters=source.Parameters;
reuseSource=isfield(previous,'EntrySHA256')&&previous.EntrySHA256==source.SHA256&& ...
    isfield(previous,'DefaultSHA256')&&previous.DefaultSHA256==source.DefaultSHA256&& ...
    isfield(previous,'Defaults');
if reuseSource
    defaults=previous.Defaults;
else
    defaults=struct();
    for p=reshape(parameters,1,[])
        if p.HasDefault&&p.DefaultSupported,defaults.(p.Name)=p.Default;end
    end
    defaults=mdemat.application.experiment.validateOptions(defaults,parameters);
end
if isfield(source,'DefaultFile')&&strlength(source.DefaultFile)>0
    optional=string({parameters(~[parameters.Positional]).Name});
    missing=setdiff(optional,string(fieldnames(defaults)));
    assert(isempty(missing),'mdemat:experiment:DefaultOptions', ...
        'The source defaults are incomplete for options: %s.',join(missing,', '));
end
provided=mdemat.application.experiment.validateOptions(provided,parameters);
file="";fileHash="";patch=struct();
if isfield(provided,'configFile'),file=string(provided.configFile);
elseif isfield(defaults,'configFile'),file=string(defaults.configFile);end
assert(isscalar(file)&&~ismissing(file),'mdemat:experiment:ConfigurationFile','configFile must be one path.');
if strlength(file)>0
    reuse=reuseSource&&isfield(previous,'File')&&string(previous.File)==file&& ...
        isfield(previous,'FileValues')&&isfield(previous,'FileSHA256');
    if reuse
        patch=previous.FileValues;file=string(previous.File);fileHash=previous.FileSHA256;
    else
        [patch,file,fileHash]=loadPersonalFile(file);
    end
    if isfield(patch,'configFile')
        assert(isempty(patch.configFile)||isscalar(string(patch.configFile))&&strlength(string(patch.configFile))==0, ...
            'mdemat:experiment:ConfigurationChain','A personal file cannot load another configFile.');
        patch=rmfield(patch,'configFile');
    end
    patch=mdemat.application.experiment.validateOptions(patch,parameters);
    % File-owned paths stay relative to that file, not a numerical worker's
    % temporary IPC directory. Explicit relative paths retain caller cwd.
    for name=["outputDirectory","outputFile","inputDir","outputDir","referenceFile"]
        if isfield(patch,name)&&isscalar(string(patch.(name)))&&strlength(string(patch.(name)))>0
            pathValue=string(patch.(name));
            if ~absolutePath(pathValue),patch.(name)=string(fullfile(fileparts(file),pathValue));end
        end
    end
end
values=merge(merge(defaults,patch),provided);
if isfield(values,'configFile'),values.configFile=file;end
if reuseSource
    % Every contributing record has already passed this exact source
    % contract. Merging does not alter values; only required presence and
    % cross-option mathematical relations need checking for an idle edit.
    required=parameters([parameters.Required]);
    missing=setdiff(string({required.Name}),string(fieldnames(values)));
    if ~isempty(missing)
        error('mdemat:experiment:MissingParameter','Required option %s must be supplied.',missing(1));
    end
else
    % Public CLI/run entrypoints never reuse a GUI observation record.
    values=mdemat.application.experiment.validateOptions(values,parameters,true);
end
values=mdemat.application.experiment.validateOptionCompatibility(source.Path,values);
origins=struct();
for name=string(fieldnames(values)).'
    origin="default";
    if isfield(patch,name),origin="file";end
    if isfield(provided,name),origin="explicit";end
    origins.(name)=origin;
end
defaultFile="";defaultHash="";
if isfield(source,'DefaultFile'),defaultFile=string(source.DefaultFile);end
if isfield(source,'DefaultSHA256'),defaultHash=string(source.DefaultSHA256);end
explicit=reshape(string(fieldnames(provided)),1,[]);fileKeys=reshape(string(fieldnames(patch)),1,[]);
info=struct('EntryFile',string(source.Path),'EntrySHA256',string(source.SHA256), ...
    'DefaultFile',defaultFile,'DefaultSHA256',defaultHash, ...
    'File',file,'FileSHA256',fileHash,'Defaults',plain(defaults), ...
    'FileValues',plain(patch),'Effective',plain(values),'ExplicitKeys',explicit, ...
    'FileKeys',fileKeys,'OverrideKeys',union(fileKeys,explicit,'stable'),'Origins',origins, ...
    'Scope',"Resolved public options after defaults < personalized file < explicit edits; numerical owners record the actual applied options");
end

function [value,file,hash]=loadPersonalFile(file)
[ok,attributes]=fileattrib(file);
assert(ok&&~attributes.directory,'mdemat:experiment:ConfigurationFile','Configuration file does not exist: %s',file);
file=string(attributes.Name);details=dir(file);
assert(details.bytes<=1024^2,'mdemat:experiment:ConfigurationFile','A personal configuration must not exceed 1 MiB.');
stream=fopen(file,'rb');assert(stream>=0,'mdemat:experiment:ConfigurationFile','Cannot read configuration file %s.',file);
guard=onCleanup(@()fclose(stream));bytes=reshape(fread(stream,1024^2+1,'*uint8'),1,[]);clear guard
assert(numel(bytes)<=1024^2,'mdemat:experiment:ConfigurationFile','Configuration changed beyond the 1 MiB limit while reading.');
hash=sha256(bytes);[~,~,extension]=fileparts(file);
if strcmpi(extension,'.json')
    text=native2unicode(bytes,'UTF-8');if ~isempty(text)&&double(text(1))==65279,text(1)=[];end
    try,value=decodeOptionsJSON(text);catch cause
        if startsWith(string(cause.identifier),"mdemat:experiment:"),rethrow(cause);end
        error('mdemat:experiment:ConfigurationJSON','Invalid configuration JSON: %s',cause.message);
    end
elseif ismember(lower(string(extension)),[".txt",".cfg"])
    [value,description]=mdemat.utils.environment.readConfig(file);
    assert(isempty(description.Paths),'mdemat:experiment:ConfigurationPaths', ...
        'Personal experiment files contain options only; MATLABPATH/SUBDIRS are not allowed.');
    % readConfig opens the file separately. Bind its bytes as well, so a
    % concurrent edit cannot pair an old identity with newly parsed values.
    stream=fopen(file,'rb');assert(stream>=0,'mdemat:experiment:ConfigurationFile','Configuration disappeared.');
    guard=onCleanup(@()fclose(stream));after=reshape(fread(stream,1024^2+1,'*uint8'),1,[]);clear guard
    assert(isequal(bytes,after),'mdemat:experiment:ConfigurationChanged','Configuration changed while it was read.');
else
    error('mdemat:experiment:ConfigurationFormat','Use a plain .json options object or an OPTION-only .txt/.cfg file.');
end
assert(isstruct(value)&&isscalar(value)&&mdemat.utils.base.isPlainValue(value), ...
    'mdemat:experiment:ConfigurationData','A personal file must contain one plain options object.');
end

function result=merge(result,patch)
for name=fieldnames(patch).',result.(name{1})=patch.(name{1});end
end
function result=plain(value)
if mdemat.utils.base.isPlainValue(value),result=value;return;end
if isstruct(value)
    result=value;
    for k=1:numel(value)
        for name=fieldnames(value).',result(k).(name{1})=plain(value(k).(name{1}));end
    end
elseif iscell(value)
    result=cellfun(@plain,value,'UniformOutput',false);
else
    result=struct('NativeClass',string(class(value)),'Meaning',"Native mathematical value; working state is not configuration data");
end
end
function yes=absolutePath(value)
if ispc,yes=~isempty(regexp(char(value),'^[A-Za-z]:[\\/]|^[\\/]','once'));
else,yes=startsWith(value,filesep);end
end
function hash=sha256(bytes)
engine=java.security.MessageDigest.getInstance('SHA-256');engine.update(typecast(bytes,'int8'));
hash=string(lower(reshape(dec2hex(typecast(engine.digest(),'uint8'),2).',1,[])));
end
