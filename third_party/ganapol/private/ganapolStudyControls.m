function [study,settings] = ganapolStudyControls(options,allowSampling)
%GANAPOLSTUDYCONTROLS Own the small reference-driver execution protocol.
%   Keep Ganapol's historical research.study.maxPoints interface local to
%   these adapters. Numerical kernels, physical scans and quadrature settings
%   are unaffected. Fourier validation has no adjustable sampling control.
arguments
    options (1,1) struct
    allowSampling (1,1) logical = true
end
research=options.research;
assert(isstruct(research)&&isscalar(research)&& ...
    all(ismember(fieldnames(research),{'config','study'})), ...
    'mdemat:execution:ResearchOptions','research accepts only scalar config and study patches.');
for name=fieldnames(research).'
    patch=research.(name{1});
    assert(isstruct(patch)&&isscalar(patch),'mdemat:execution:ResearchOptions', ...
        'Research patches must be scalar structs.');
end
if options.smoke&&~isempty(fieldnames(research))
    error('mdemat:execution:ResearchSmokeConflict', ...
        'Use research for a bounded normal run, or smoke separately.');
end
assert(~isfield(research,'config')||isempty(fieldnames(research.config)), ...
    'mdemat:ganapol:ResearchOptions', ...
    'Reference drivers retain their physical scans; use research.study.maxPoints to limit transport sampling.');
study=struct();
if allowSampling,study.MaxPoints=Inf;end
if isfield(research,'study')
    patch=research.study;allowed={};
    if allowSampling,allowed={'maxPoints'};end
    assert(all(ismember(fieldnames(patch),allowed)),'mdemat:execution:ResearchOptions', ...
        'Select only this reference driver''s declared study parameters.');
    if isfield(patch,'maxPoints'),study.MaxPoints=patch.maxPoints;end
end
if allowSampling
    assert(isnumeric(study.MaxPoints)&&isscalar(study.MaxPoints)&& ...
        isreal(study.MaxPoints)&&study.MaxPoints>0&& ...
        (study.MaxPoints==Inf||isfinite(study.MaxPoints)&&study.MaxPoints==fix(study.MaxPoints)), ...
        'mdemat:ganapol:Sampling','maxPoints must be a positive integer or Inf.');
    if options.smoke,study.MaxPoints=min(study.MaxPoints,2);end
end
settings=struct('Smoke',options.smoke,'Plot',options.plot, ...
    'Verbose',options.verbose,'Write',strlength(options.outputDirectory)>0, ...
    'OutputDirectory',options.outputDirectory,'Overwrite',options.overwrite);
if settings.Smoke
    settings.Plot=false;settings.Verbose=false;settings.Write=false;
    settings.OutputDirectory="";
end
end
