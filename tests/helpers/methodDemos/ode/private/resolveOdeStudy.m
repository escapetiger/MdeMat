function study = resolveOdeStudy(options,defaults)
%RESOLVEODESTUDY Resolve only this entry's declared direct-integrator study.
callerPath=path;supportPath=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
[~,study]=methodsupport.studyConfig(struct(),methodsupport.exampleOptions(options),defaults);
names=fieldnames(study);
for index=1:numel(names)
    name=names{index};value=study.(name);
    valid=isnumeric(value) && isreal(value) && isvector(value) && ~isempty(value) && ...
        all(isfinite(value)) && all(value>0);
    if isscalar(defaults.(name)),valid=valid && isscalar(value);end
    if ismember(name,{'InteriorPoints','GridPoints'})
        valid=valid && all(value==fix(value)) && all(value>=3);
    elseif endsWith(name,'Steps') || strcmp(name,'TimeSteps')
        valid=valid && numel(unique(value))==numel(value) && all(diff(value)<0);
    end
    assert(valid,'mdemat:examples:ResearchStudy', ...
        'Study.%s must contain finite positive parameters with the declared shape; scans decrease strictly.',name);
end
end
