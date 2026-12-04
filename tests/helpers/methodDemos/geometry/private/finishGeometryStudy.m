function result = finishGeometryStudy(details,tables,options,entry,elapsed,study)
%FINISHGEOMETRYSTUDY Preserve measured geometry and the common result contract.
%   Each entry owns the figures it creates and writes only to an explicitly
%   requested directory. The report measures execution, not numerical accuracy.
details.ResearchStudy=study;
details.StudyElapsedSeconds=elapsed;
report=struct('Schema','MdeMat.geometryStudyReport','Version',1, ...
    'BeforeExportSeconds',elapsed,'Study',study);
manifest=struct();
if strlength(options.outputDirectory)>0
    manifest=mdemat.custom.execution.writeStudyTables(options.outputDirectory,tables, ...
        prefix=string(entry),report=report,overwrite=options.overwrite);
end
visualization=[];
if options.plot,visualization=setdiff(findall(groot,'Type','figure'),options.figuresBefore);end
meshType="notApplicable";solution=details;
if isfield(options,'meshType'),meshType=options.meshType;end
if isfield(details,'mesh'),solution=details.mesh;end
result=mdemat.common.execution.exampleResult("geometry","diagnostic",meshType, ...
    solution=solution,tables=tables,report=report,manifest=manifest, ...
    visualization=visualization,details=details);
end
