function [id,parameters]=migrateBoundaryStudy(id,parameters,legacySession)
%MIGRATEBOUNDARYSTUDY Preserve the effective data of retired boundary leaves.
% This is a saved-data conversion, not a callable compatibility solver.
file=fullfile(mdemat.utils.environment.toolboxRoot(),'resources','study-migrations.json');
record=jsondecode(fileread(file));entries=reshape(record.Entries,1,[]);
position=find(string({entries.Id})==id,1);if isempty(position),return;end
if isfield(parameters,'configFile')&&strlength(string(parameters.configFile))>0
    error('mdemat:experiment:SavedExampleReview', ...
        ['The saved boundary-specific study uses a personal options file. ' ...
        'Convert its domainLength/waveModes and model settings to the unified entry before importing. No file was changed.']);
end
entry=entries(position);
% Decode only unambiguous saved legacy aliases before filling old defaults.
if legacySession&&isfield(parameters,'research')
    legacy=parameters.research;parameters=rmfield(parameters,'research');
    assert(isstruct(legacy)&&isscalar(legacy)&&all(ismember(fieldnames(legacy),{'config','study'})), ...
        'mdemat:experiment:LegacyConfiguration','Saved research accepts only config/study data.');
    aliases=struct('nx','resolution','xBasisOrder','degree','nLevels','levels', ...
        'tFinal','finalTime','nDims','dimension','L','domainLength', ...
        'schemeName','method','tOdeIntName','integrator');
    for section=string(fieldnames(legacy)).'
        patch=legacy.(section);assert(isstruct(patch)&&isscalar(patch), ...
            'mdemat:experiment:LegacyConfiguration','Saved config/study must be scalar data records.');
        for key=string(fieldnames(patch)).'
            target=key;value=patch.(key);
            if isfield(aliases,key),target=string(aliases.(key));end
            if key=="xBasisOrder",value=value-1;end
            assert(isfield(entry.Defaults,target),'mdemat:experiment:LegacyConfiguration', ...
                'Saved option research.%s.%s has no unambiguous original control.',section,key);
            assert(~isfield(parameters,target)||isempty(parameters.(target))||isequaln(parameters.(target),value), ...
                'mdemat:experiment:LegacyConfigurationConflict','Conflicting saved values for %s.',target);
            parameters.(target)=value;
        end
    end
end
inheritedKeys=strings(1,0);
if legacySession
    for key=["resolution","degree","levels"]
        if isfield(parameters,key)&&isempty(parameters.(key))
            inheritedKeys(end+1)=key;parameters=rmfield(parameters,key); %#ok<AGROW>
        end
    end
end
if string(entry.Target)=="poissonStudy"&&isfield(parameters,'plotTimes')
    assert(isempty(parameters.plotTimes),'mdemat:experiment:SavedExampleReview', ...
        'A stationary problem has no observation times. Remove plotTimes before importing.');
    parameters=rmfield(parameters,'plotTimes');
end
old=entry.Defaults;
for key=string(fieldnames(parameters)).',old.(key)=parameters.(key);end
d=old.dimension;L=old.domainLength;
validateattributes(d,{'double'},{'real','finite','scalar','integer','>=',1,'<=',3});
validateattributes(L,{'double'},{'real','finite','scalar','positive'});
pair=[0,L];if string(entry.DomainConvention)=="symmetric-half-width",pair=[-L,L];end
parameters=rmfield(old,intersect(fieldnames(old),{'domainLength','waveModes'}));
parameters.domainBounds=repmat(pair,1,d);parameters.waveNumbers=[];
if isfield(old,'waveModes')
    modes=old.waveModes;if isscalar(modes),modes=repmat(modes,1,d);end
    assert(numel(modes)==d,'mdemat:example:WaveModes','Supply one mode number per coordinate.');
    parameters.waveNumbers=pi/L*reshape(modes,1,[]);
    if entry.WaveMultiplier==2,parameters.waveNumbers=2*parameters.waveNumbers;end
end
% Preserve coefficients selected in the original body, separately from its JSON defaults.
if isfield(entry.DerivedDefaults,'diffusion2D')&&d==2&&isempty(old.diffusion)
    parameters.diffusion=entry.DerivedDefaults.diffusion2D;
end
parameters.dataPreset=string(entry.DataPreset);parameters.boundary=string(entry.Boundary);
parameters.experiment=string(entry.Experiment);id=string(entry.Target);
% Restore native scalar/vector/cell types before a direct named-argument call.
family="elliptic";
if id=="transportStudy",family="hyperbolic";elseif id=="heatStudy",family="parabolic";end
source=mdemat.application.experiment.inspectExampleSource(fullfile( ...
    mdemat.utils.environment.toolboxRoot(),'examples',family,id+".m"));
parameters=mdemat.application.experiment.validateOptions(parameters,source.Parameters);
% A legacy inheritance marker must remain inherited when the current source
% has the identical effective default. Differing old defaults remain explicit
% so changing the public entry cannot silently change the mathematical case.
for key=inheritedKeys
    index=find(string({source.Parameters.Name})==key,1);
    declaration=source.Parameters(index);
    if declaration.HasDefault&&isequaln(parameters.(key),declaration.Default)
        parameters=rmfield(parameters,key);
    end
end
end
