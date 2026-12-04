function config=radiationCheckpointConfig(config,options)
%RADIATIONCHECKPOINTCONFIG Preserve case ownership with custom time filenames.
% Final-study/cache names retain their automatic scientific identities.
custom=any(strlength([options.checkpointPrefix,options.checkpointPostfix, ...
    options.checkpointFigureName])>0);
if options.write&&(custom||~isfield(config,'ckptDir'))
    [~,entry]=fileparts(options.optionInfo.EntryFile);
    identity=struct('Entry',entry,'MeshType',options.meshType,'MeshSeed',options.meshSeed);
    for key=["id","nx","nu","nv","xBasisOrder","epsilon","dt","cfl","tFinal","tOdeIntName", ...
            "ckptPrefix","ckptPostfix"]
        if isfield(config,key),identity.(key)=config.(key);end
    end
    stamp=mdemat.utils.base.hash(unicode2native(jsonencode(identity),'UTF-8'));
    config.ckptDir=fullfile(options.outputDirectory,options.meshType, ...
        "seed"+string(options.meshSeed),"case_"+string(stamp));
end
if strlength(options.checkpointPrefix)>0,config.ckptPrefix=char(options.checkpointPrefix);end
if strlength(options.checkpointPostfix)>0,config.ckptPostfix=char(options.checkpointPostfix);end
if strlength(options.checkpointFigureName)>0,config.ckptFigureName=char(options.checkpointFigureName);end
config.ckptOverwrite=options.overwrite;
if options.write,config.ckptTimeStamps=options.checkpointTimes;
else,config.ckptTimeStamps=[];end
end
