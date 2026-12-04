function [study, modelOptions] = studyParameters(options, defaults)
%STUDYPARAMETERS Resolve a research scan before constructing each model.
%   Study keys are validated once against the entrypoint's explicit defaults;
%   returned modelOptions retains Research.Config and removes Research.Study.
%   Each model subsequently passes modelOptions to studyConfig so its own
%   model defaults and callbacks govern the numeric configuration patch.
arguments
    options (1,1) struct
    defaults (1,1) struct
end
modelOptions = options; research = struct();
if isfield(options,'Research'), research = options.Research; end
assert(isstruct(research) && isscalar(research) && ...
    (isempty(fieldnames(research)) || all(ismember(fieldnames(research),{'Config','Study'}))), ...
    'mdemat:execution:ResearchOptions','Research accepts only Config and Study patches.');
if isfield(options,'Smoke') && options.Smoke && ~isempty(fieldnames(research))
    error('mdemat:execution:ResearchSmokeConflict','Use Research for a bounded normal run, or Smoke separately.');
end
studyResearch = struct();
if isfield(research,'Study')
    studyResearch.Study = research.Study;
    research = rmfield(research,'Study');
end
[~,study] = methodsupport.studyConfig(struct(), ...
    struct('Research',studyResearch,'Smoke',false),defaults);
modelOptions.Research = research;
end
