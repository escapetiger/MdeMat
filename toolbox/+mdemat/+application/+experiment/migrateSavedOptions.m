function parameters=migrateSavedOptions(definition,parameters,legacySession)
%MIGRATESAVEDOPTIONS One-way import of unambiguous saved GUI configurations.
% New CLI/options files never accept a second research/config namespace.
% Ambiguous aliases or removed mathematical inputs require explicit review.
arguments
    definition (1,1) struct
    parameters (1,1) struct
    legacySession (1,1) logical = false
end
hasResearch=isfield(parameters,'research');
if ~hasResearch&&~legacySession,return;end
assert(mdemat.utils.base.isPlainValue(parameters),'mdemat:experiment:LegacyConfiguration', ...
    'Saved options must contain plain data.');
if ~hasResearch,return;end
legacy=parameters.research;parameters=rmfield(parameters,'research');
assert(isstruct(legacy)&&isscalar(legacy)&&all(ismember(fieldnames(legacy),{'config','study'})), ...
    'mdemat:experiment:LegacyConfiguration','The old research object accepts only config/study data.');
old=["tFinal","nx","xBasisOrder","nLevels","schemeName","tOdeIntName", ...
    "xBasisType","xBasisPattern","xPenaltyType","L","T0","vBBox","nh", ...
    "kappa","delta","tSplitName","xOpAType","xOpBType","nDims", ...
    "vDimReduction","verbose","ckptTimeStamps","nu","nv", ...
    "ckptPrefix","ckptPostfix","ckptFigureName","id"];
current=["finalTime","resolution","degree","levels","method","integrator", ...
    "basisType","basisPattern","penaltyType","domainLength","temperature","velocityBounds","modes", ...
    "waveNumber","amplitude","splitting","operatorA","operatorB","dimension", ...
    "velocityReduction","verbosity","checkpointTimes","macroModes","microOrdinates", ...
    "checkpointPrefix","checkpointPostfix","checkpointFigureName","modelVariant"];
if string(definition.Family)=="plasma",current(old=="tOdeIntName")="integrators";end
names=string({definition.Source.Parameters.Name});
for section=reshape(string(fieldnames(legacy)),1,[])
    patch=legacy.(section);assert(isstruct(patch)&&isscalar(patch), ...
        'mdemat:experiment:LegacyConfiguration','Old config/study sections must be scalar objects.');
    for key=reshape(string(fieldnames(patch)),1,[])
        target=key;value=patch.(key);
        if ~ismember(target,names)
            position=find(old==key,1);if ~isempty(position),target=current(position);end
            if key=="xBasisOrder"&&target=="degree",value=value-1;end
        end
        assert(ismember(target,names),'mdemat:experiment:LegacyConfiguration', ...
            'Old option research.%s.%s has no unambiguous current option. Recreate this configuration using the current options table.',section,key);
        supplied=struct();supplied.(target)=value;
        incoming=mdemat.application.experiment.validateOptions(supplied,definition.Source.Parameters);
        if isfield(parameters,target)
            supplied=struct();supplied.(target)=parameters.(target);
            existing=mdemat.application.experiment.validateOptions(supplied,definition.Source.Parameters);
            assert(isequaln(existing.(target),incoming.(target)), ...
                'mdemat:experiment:LegacyConfigurationConflict', ...
                'Old configuration contains conflicting values for %s. Select the intended value explicitly.',target);
        end
        parameters.(target)=incoming.(target);
    end
end
end
