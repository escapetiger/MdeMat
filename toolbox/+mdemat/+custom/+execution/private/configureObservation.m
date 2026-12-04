function configureObservation(scheme)
%CONFIGUREOBSERVATION Supply model defaults without creating numerical tools.
%   Called once after candidate normalization. Explicit observation records
%   supplied by the caller are preserved; initialize may provide additional
%   model-owned physical reconstruction callbacks.
config = scheme.Config;
modelKeys=scheme.modelConfigurationKeys();
isObservation=@(name) isfield(config,name)&&~ismember(name,modelKeys);
components = struct(); exacts = struct();
if isObservation('components'),components=config.components;end
if isObservation('exact') && ~isempty(config.exact)
    if isstruct(config.exact)
        exacts=config.exact;
    elseif strlength(scheme.DefaultExactField)>0
        exacts.(char(scheme.DefaultExactField))=config.exact;
    else
        error('mdemat:execution:ExactFieldRequired', ...
            'The model must declare the field associated with a scalar exact reference.');
    end
end
plot=scheme.Observation.Plot; analysis=scheme.Observation.Analysis;
if isempty(fieldnames(plot.Components)),plot.Components=components;end
if isempty(fieldnames(analysis.Components)),analysis.Components=components;end
if isempty(fieldnames(plot.Exacts)),plot.Exacts=exacts;end
if isempty(fieldnames(analysis.Exacts)),analysis.Exacts=exacts;end
if isempty(plot.Title) && isfield(config,'titlePrefix'),plot.Title=config.titlePrefix;end
if isempty(fieldnames(analysis.Reductions))
    norms={'L1','L2','max'};
    if isObservation('errorTypes'),norms=config.errorTypes;end
    fields=fieldnames(analysis.Components);
    for index=1:numel(fields)
        analysis.Reductions.(fields{index})=struct('x',{norms},'v','');
    end
end
scheme.setObservation('plot',plot);scheme.setObservation('analysis',analysis);
% Verbosity is translated once; callers can then adjust observations
% without mutating the frozen numerical inputs or checkpoint identity.
scheme.setObservation('runtime', struct('Level', min(2, floor(config.verbose))));
end
