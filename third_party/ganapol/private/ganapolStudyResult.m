function result = ganapolStudyResult(experiment, options, reference, metadata)
%GANAPOLSTUDYRESULT Common interface for independent analytic reference studies.
arguments
    experiment (1,1) string
    options (1,1) struct
    reference (1,1) struct
    metadata.scanParameter (1,1) string = ""
    metadata.geometry (1,1) string = ""
    metadata.source (1,1) string = ""
    metadata.duration (1,1) double = 0
    metadata.visualization = []
end
report = struct('Status',"COMPLETED",'Assessment',"UNVERIFIED", ...
    'Duration',metadata.duration,'Geometry',metadata.geometry,'Source',metadata.source);
if isfield(reference,'Flux')
    points = numel(reference.Points);scans = size(reference.Flux,1);
    % MATLAB repelem expands a scalar into a row; table columns stay N-by-1
    % for both one-scan and multi-scan studies.
    scanId = reshape(repelem((1:scans).',points),[],1);
    coordinate = repmat(reference.Points(:),scans,1);
    flux = reshape(reference.Flux.',[],1);
    values = reference.(metadata.scanParameter);
    assert(numel(values)==scans,'mdemat:ganapol:Scan','Scan parameter and solution rows must agree.');
    scanValue = reshape(repelem(values(:),points),[],1);
    scanParameter = repmat(metadata.scanParameter,numel(coordinate),1);
    fluxTable = table(scanId,scanParameter,scanValue,coordinate,flux, ...
        'VariableNames',{'Scan','Parameter','Value','Coordinate','Flux'});
    fluxTable.Properties.UserData = struct('Geometry',metadata.geometry,'Source',metadata.source, ...
        'ScanParameter',metadata.scanParameter,'AngularPoints',reference.AngularPoints, ...
        'FourierOrder',reference.FourierOrder,'SingularValuesArePhysical',true);
    tables = struct('Flux',fluxTable);solution = reference.Flux;
    report.SingularSamples = find(isinf(reference.Flux));
else
    caseId = (1:numel(reference.Computed)).';
    computed = reference.Computed(:);comparison = reference.Comparison(:);
    comparisonConverged = ~ismember(caseId,reference.UnconvergedComparisons);
    validation = table(caseId,computed,comparison,comparisonConverged, ...
        'VariableNames',{'Case','Computed','FiniteCutoffComparison','ComparisonConverged'});
    tables = struct('Validation',validation);solution = reference.Computed;
    report.UnconvergedComparisons = reference.UnconvergedComparisons;
end
manifest = struct();
if options.Write
    directory = mdemat.utils.environment.outputDirectory(char(experiment),options.OutputDirectory);
    manifest = mdemat.utils.io.writeTables(directory,tables,prefix=experiment, ...
        metadata=struct('Experiment',experiment,'Report',report), ...
        overwrite=options.Overwrite,createDirectory=true);
    recordFile = fullfile(directory,char(experiment+"_reference.json"));
    mdemat.utils.io.writeRecord(recordFile,reference,overwrite=options.Overwrite,createDirectory=true);
    manifest.ReferenceFile = string(recordFile);
end
result = mdemat.common.execution.exampleResult("ganapol",experiment,"notApplicable", ...
    solution=solution,tables=tables,report=report,manifest=manifest, ...
    visualization=metadata.visualization,details=struct('Reference',reference));
end
