function report=workbenchPreviewBenchmark(options)
%WORKBENCHPREVIEWBENCHMARK Bounded wide-table and long-report measurements.
%   Three raw samples follow separate first calls. No Figure is created and
%   no numerical solver is run. Input values and metadata remain unchanged.
arguments
    options.outputFile (1,1) string = ""
    options.overwrite (1,1) logical = false
end
rows=500;columns=200;textCharacters=100000;repetitions=3;
source=array2table(reshape(sin(1:rows*columns),rows,columns));
source.Properties.UserData=struct('Meaning',"Finite scientific-data preview workload");
text=string(repmat('数',1,textCharacters));record=struct('Description',text,'Residual',1e-17);
originalTable=source;originalRecord=record;
clock=tic;[preview,description]=mdemat.application.experiment.previewTable(source);
firstTable=toc(clock);
clock=tic;lines=mdemat.application.experiment.formatReport(record);
firstReport=toc(clock);
tableSeconds=zeros(1,repetitions);reportSeconds=tableSeconds;
for index=1:repetitions
    clock=tic;mdemat.application.experiment.previewTable(source);tableSeconds(index)=toc(clock);
    clock=tic;mdemat.application.experiment.formatReport(record);reportSeconds(index)=toc(clock);
end
assert(isequaln(source,originalTable)&&isequaln(record,originalRecord), ...
    'mdemat:benchmark:PreviewMutation','Previewing must preserve all source values and metadata.');
assert(isequal(size(preview),[200,32])&&max(strlength(preview),[],'all')<=240, ...
    'mdemat:benchmark:PreviewBounds','The default table preview must bound rows, columns and cell text.');
assert(strlength(join(lines,newline))<=48000&&numel(lines)<=2000, ...
    'mdemat:benchmark:ReportBounds','A large leaf must not bypass the report display budgets.');
report=struct('Version','1.0.0','MATLAB',version,'Release',version('-release'), ...
    'ThreadLimit',maxNumCompThreads(),'Input',struct('TableShape',size(source), ...
    'TextCharacters',textCharacters,'Repetitions',repetitions), ...
    'Table',struct('FirstSeconds',firstTable,'RawSeconds',tableSeconds, ...
    'MedianSeconds',median(tableSeconds),'PreviewShape',size(preview),'Description',description), ...
    'Report',struct('FirstSeconds',firstReport,'RawSeconds',reportSeconds, ...
    'MedianSeconds',median(reportSeconds),'DisplayedEntries',numel(lines), ...
    'DisplayedCharacters',strlength(join(lines,newline))), ...
    'OriginalValuesAndMetadataUnchanged',true,'OraclesPassed',true, ...
    'Scope','Finite helper-only preview benchmark; excludes GUI construction, IPC, graphics, and numerical solve time. Compare matching workloads and environments; no hardware timing threshold is asserted.');
if strlength(options.outputFile)>0
    mdemat.utils.io.writeRecord(options.outputFile,report,createDirectory=true,overwrite=options.overwrite);
end
end
