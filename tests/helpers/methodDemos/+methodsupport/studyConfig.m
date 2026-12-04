function [config, study] = studyConfig(config, options, studyDefaults, modelKeys, smokePreset)
%STUDYCONFIG Bind explicit research parameters and output policy.
%   Research.Config patches explicitly exposed model keys; Research.Study patches only
%   the studyDefaults supplied by this entrypoint. The optional second output
%   returns resolved study parameters, e.g. NLevels or an actual scan vector.
%   Empty Research preserves the complete original default. Smoke is a
%   separate short nonwriting contract and cannot silently replace Research.
if nargin < 3, studyDefaults = struct(); end
if nargin < 5, smokePreset=struct(); end
assert(isstruct(smokePreset) && isscalar(smokePreset) && ...
    all(ismember(fieldnames(smokePreset),{'Config','Study'})), ...
    'mdemat:execution:StudyOptions','Smoke presets declare only Config and Study patches.');
assert(isstruct(config) && isscalar(config) && isstruct(options) && isscalar(options) && ...
    isstruct(studyDefaults) && isscalar(studyDefaults), ...
    'mdemat:execution:StudyOptions', 'Model, options and study defaults must be scalar structs.');
if nargin < 4, modelKeys = fieldnames(config); end
research = struct();
if isfield(options, 'Research'), research = options.Research; end
assert(isstruct(research) && isscalar(research) && ...
    (isempty(fieldnames(research)) || all(ismember(fieldnames(research), {'Config','Study'}))), ...
    'mdemat:execution:ResearchOptions', 'Research accepts only Config and Study scalar patches.');
smoke = isfield(options, 'Smoke') && options.Smoke;
if smoke && ~isempty(fieldnames(research))
    error('mdemat:execution:ResearchSmokeConflict', 'Use Research for a bounded normal run, or Smoke for its separate contract.');
end
study = studyDefaults;
if isfield(research,'Config')
    patch = research.Config;
    if ~isstruct(patch) || ~isscalar(patch) || ...
            (~isempty(fieldnames(patch)) && ~all(ismember(fieldnames(patch),modelKeys)))
        error('mdemat:execution:ResearchOptions','Research.Config includes a field not exposed by this model preset.');
    end
    % A declared optional key need not already occur in a preset/config file.
    % The owner whitelist above is the authority; omitted keys stay omitted.
    config = applyPatch(config,patch,'model',true);
end
if isfield(research, 'Study'), study = applyPatch(study, research.Study, 'study'); end
if isfield(options, 'Overwrite') && (isfield(config, 'ckptOverwrite') || ...
        isfield(config, 'tFinal') || isfield(config, 'tOdeIntName'))
    config.ckptOverwrite = options.Overwrite;
end
if isfield(options, 'Write') && ~options.Write && isfield(config, 'ckptTimeStamps')
    config.ckptTimeStamps = [];
end
if ~smoke, return; end
if isfield(smokePreset,'Config')
    assert(all(ismember(fieldnames(smokePreset.Config),union(fieldnames(config),modelKeys))), ...
        'mdemat:execution:ResearchOptions','Smoke patches may select only owner-declared model keys.');
    config=applyPatch(config,smokePreset.Config,'smoke model',true);
end
if isfield(smokePreset,'Study'), study=applyPatch(study,smokePreset.Study,'smoke study'); end
end

function result = applyPatch(result, patch, kind, allowDeclaredNew)
if nargin<4,allowDeclaredNew=false;end
if ~isstruct(patch) || ~isscalar(patch) || ...
        (~allowDeclaredNew && ~isempty(fieldnames(patch)) && ~all(isfield(result, fieldnames(patch))))
    error('mdemat:execution:ResearchOptions', 'Select only declared %s research parameters.', kind);
end
names = fieldnames(patch);
for index = 1:numel(names), result.(names{index}) = patch.(names{index}); end
end
