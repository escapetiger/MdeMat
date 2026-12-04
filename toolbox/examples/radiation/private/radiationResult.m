function result = radiationResult(experiment,options,state,payload,cases)
%RADIATIONRESULT Assemble a live result and the complete scientific scan.
tables=struct();report=struct();manifest=struct();solution=[];
for k=1:numel(cases)
    current=cases{k}.Result;
    if isfield(current,'Tables')
        names=fieldnames(current.Tables);
        for j=1:numel(names)
            tables.(sprintf('case%03d_%s',k,names{j}))=current.Tables.(names{j});
        end
    end
end
if isstruct(payload) && isfield(payload,'RunReport')
    report=payload.RunReport;
elseif isstruct(payload) && isfield(payload,'execution')
    report=payload.execution;
end
if isstruct(payload) && isfield(payload,'state'),payload=rmfield(payload,'state');end
if ~isempty(state),solution=state.Dofs;end
visualization=setdiff(findall(groot,'Type','figure'),options.beforeFigures);
references=[];
if isstruct(payload)&&isscalar(payload)&&isfield(payload,'References')
    references=payload.References;payload=rmfield(payload,'References');
end
details=struct('Cases',{cases},'Assessment',payload,'Options',options.optionInfo);
if ~isempty(references),details.References=references;end
if isfield(options,'referencePreview'),details.References=options.referencePreview;end
if isfield(options,'referencePreviewStatus'),details.ReferenceStatus=options.referencePreviewStatus;end
if isstruct(payload)&&isscalar(payload)&&isfield(payload,'DisplayResolution')
    details.DisplayResolution=payload.DisplayResolution;
end
if experiment=="gaussianRadiationExample"
    details.VelocitySweeps=struct('VaryNv',gaussianParameters("varyNv"), ...
        'VaryNu',gaussianParameters("varyNu"));
end
if options.write && ~isempty(fieldnames(tables))
    manifest=mdemat.custom.execution.writeStudyTables(options.outputDirectory,tables, ...
        prefix=experiment,report=report,metadata=struct('Problem','radiation','Study',experiment), ...
        overwrite=options.overwrite);
end
if options.write
    artifacts=dir(fullfile(options.outputDirectory,'**','*'));
    artifacts=artifacts(~[artifacts.isdir]);
    manifest.OutputDirectory=options.outputDirectory;
    manifest.Artifacts=string(arrayfun(@(file)fullfile(file.folder,file.name), ...
        artifacts,'UniformOutput',false));
end
result=mdemat.common.execution.exampleResult("radiation",experiment,options.meshType, ...
    state=state,solution=solution,tables=tables,report=report,manifest=manifest,visualization=visualization,details=details);
end
