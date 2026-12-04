function [options,study] = resolveGeometryStudy(options,defaults)
%RESOLVEGEOMETRYSTUDY Resolve declared mesh/demo parameters before side effects.
callerPath=path;supportPath=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fullfile(fileparts(mdemat.utils.environment.toolboxRoot()),'tests','helpers','methodDemos'));
[~,study]=methodsupport.studyConfig(struct(),methodsupport.exampleOptions(options),defaults);
names=fieldnames(study);
for index=1:numel(names)
    name=names{index};value=study.(name);
    valid=isnumeric(value) && isreal(value) && isvector(value) && ~isempty(value) && ...
        all(isfinite(value)) && all(value>0);
    if isscalar(defaults.(name)),valid=valid && isscalar(value);end
    if ~ismember(name,{'GridSpacing','ElementSize'})
        valid=valid && all(value==fix(value)) && all(value>=2);
    end
    if strcmp(name,'RandomVertices'),valid=valid && value>=4;end
    assert(valid,'mdemat:examples:ResearchStudy','Study.%s has invalid geometry parameters.',name);
end
if options.smoke
    options.plot=false;options.verbose=false;options.outputDirectory="";
    if isfield(study,'MemoryVertices'),study.MemoryVertices=8;end
    if isfield(study,'ElementSize'),study.ElementSize=0.25;end
end
options.figuresBefore=findall(groot,'Type','figure');
end
