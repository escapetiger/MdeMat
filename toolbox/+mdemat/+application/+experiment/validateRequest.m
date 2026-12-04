function request=validateRequest(idOrDefinition,parameters)
%VALIDATEREQUEST Resolve one reviewed plain-options request without mathematics.
% Parameters retains genuine explicit overrides; EffectiveParameters is the
% complete merged input. Configuration records file identities and origins.
if nargin<2,parameters=struct();end
if isstruct(idOrDefinition)
    assert(iscalarDefinition(idOrDefinition),'mdemat:experiment:InvalidDefinition', ...
        'A definition must contain one declared Id.');
    idOrDefinition=idOrDefinition.Id;
end
definition=mdemat.application.experiment.exampleDefinition(idOrDefinition);
if ~definition.Runnable
    error('mdemat:experiment:SourceContract','The saved option contract needs review: %s', ...
        join(definition.SchemaDiagnostics,newline));
end
if ischar(parameters)||isstring(parameters)
    require(ischar(parameters)&&isrow(parameters)||isstring(parameters)&&isscalar(parameters), ...
        "parameters",'one JSON object');
    try,parameters=decodeOptionsJSON(char(parameters));catch failure
        error('mdemat:experiment:InvalidJSON','Invalid parameter JSON: %s',failure.message);
    end
end
assertRecord(parameters,'parameters');assertPlain(parameters,'parameters');
% exampleDefinition has just inspected this managed entry. Reuse that same
% observed contract; do not reopen the source/default files twice.
source=definition.Source;
[effective,configuration]=resolveOptionsFromSource(source,parameters);
parameters=mdemat.application.experiment.validateOptions(parameters,source.Parameters);
% Keep presence, while using the same owner-compatible normalization as the
% effective input (notably a single angular velocity pair decoded from JSON).
for key=fieldnames(parameters).',parameters.(key{1})=effective.(key{1});end
if isfield(effective,'runtime'),effective.runtime=validateRuntime(effective.runtime);end
if definition.Id=="mergePlasmaResults"
    require(isfield(effective,'inputDir')&&isfolder(effective.inputDir),"inputDir",'an existing directory');
end
request=struct('Id',definition.Id,'Definition',definition,'Parameters',parameters, ...
    'EffectiveParameters',effective,'Configuration',configuration);
end
function yes=iscalarDefinition(value)
yes=isscalar(value)&&isfield(value,'Id');
end

function settings=validateRuntime(settings)
assertRecord(settings,'runtime');
allowed=["Level","UpdateInterval","MemoryInterval","MemoryEnabled","File","Style"];
require(all(ismember(string(fieldnames(settings)),allowed)),"runtime", ...
    'Level/UpdateInterval/MemoryInterval/MemoryEnabled/File/Style; callbacks belong to the runner');
% Reuse the existing observation policy validator, not a second protocol.
mdemat.utils.analyze.progressSettings(settings);
end

function assertRecord(value,name)
require(isstruct(value)&&isscalar(value),name,'a scalar JSON object');
end

function assertPlain(value,name)
if isstruct(value)
    names=fieldnames(value);
    for k=1:numel(value)
        for field=names.'
            require(~strcmpi(field{1},'Callback'),name,'data without callbacks');
            assertPlain(value(k).(field{1}),name+"."+field{1});
        end
    end
elseif iscell(value)
    for k=1:numel(value),assertPlain(value{k},name);end
else
    require(isnumeric(value)||islogical(value)||ischar(value)||isstring(value),name, ...
        'ordinary numeric, logical, text, cell or struct data; executable objects are not accepted');
end
end

function require(condition,name,expected)
if ~condition,error('mdemat:experiment:InvalidParameter','%s requires %s.',name,expected);end
end
