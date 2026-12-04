function config=plasmaCheckpointConfig(config,options)
%PLASMACHECKPOINTCONFIG Bind time-checkpoint names after a case is resolved.
% Final-study/cache names remain automatic. Custom time-checkpoint basenames
% cannot collapse distinct scan cases onto the same owned directory.
custom=any(strlength([options.checkpointPrefix,options.checkpointPostfix, ...
    options.checkpointFigureName])>0);
if options.write&&(custom||~isfield(config,'ckptDir'))
    [~,entry]=fileparts(options.optionInfo.EntryFile);
    identity=struct('Entry',entry,'MeshType',options.meshType,'MeshSeed',options.meshSeed);
    for key=["id","nx","nh","xBasisOrder","epsilon","tau0","dt","cfl","tFinal","tOdeIntName", ...
            "ckptPrefix","ckptPostfix"]
        if isfield(config,key),identity.(key)=config.(key);end
    end
    stamp=mdemat.utils.base.hash(unicode2native(jsonencode(identity),'UTF-8'));
    config.ckptDir=fullfile(options.outputDirectory,"case_"+string(stamp));
end
if strlength(options.checkpointPrefix)>0,config.ckptPrefix=char(options.checkpointPrefix);end
if strlength(options.checkpointPostfix)>0,config.ckptPostfix=char(options.checkpointPostfix);end
if strlength(options.checkpointFigureName)>0,config.ckptFigureName=char(options.checkpointFigureName);end
config.ckptOverwrite=options.overwrite;
if options.write,config.ckptTimeStamps=options.checkpointTimes;
else,config.ckptTimeStamps=[];end
end
