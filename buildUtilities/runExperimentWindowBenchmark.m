function report=runExperimentWindowBenchmark(options)
%RUNEXPERIMENTWINDOWBENCHMARK Measure bounded previews and passive observation.
%   Add buildUtilities, then call this function in a fresh MATLAB process.
%   TIMEIT samples retain complete workload overhead; no speedup threshold is
%   imposed. Hidden window creation uses a fixed number of calls, not TIMEIT.
arguments
    options.outputFile (1,1) string = ""
    options.repetitions (1,1) double {mustBeInteger,mustBePositive} = 3
    options.guiRepeats (1,1) double {mustBeInteger,mustBePositive} = 3
end
root=fileparts(fileparts(mfilename('fullpath')));
originalPath=path;pathGuard=onCleanup(@()path(originalPath)); %#ok<NASGU>
addpath(fullfile(root,'toolbox'));
if strlength(options.outputFile)==0
    options.outputFile=fullfile(root,'outputs','checks','experiment-window-performance.json');
end
report=struct('Schema','MdeMat.experimentWindowBenchmark','Version','1.0.0', ...
    'CreatedUTC',char(datetime('now',TimeZone='UTC')), ...
    'Environment',struct('MATLAB',version,'Release',version('-release'), ...
    'Computer',computer,'Architecture',computer('arch')), ...
    'Parameters',struct('SmallRows',200,'LargeRows',200000,'PreviewRows',200, ...
    'AcceptedSteps',100,'TimeitRepetitions',options.repetitions,'HiddenWindowRepetitions',options.guiRepeats), ...
    'Interpretation','Measured wall time in this process; whos reports retained MATLAB values, not allocator peak. Preview timing excludes source table construction and GUI rendering. Observer timing excludes GUI callbacks.', ...
    'TablePreview',struct(),'ProgressObserver',struct(),'HiddenWindow',struct(), ...
    'AllCasesCompleted',false);
try
    report.TablePreview=previewBenchmark(options.repetitions);
catch failure
    report.TablePreview=failureRecord(failure);
end
try
    report.ProgressObserver=observerBenchmark(options.repetitions);
catch failure
    report.ProgressObserver=failureRecord(failure);
end
try
    report.HiddenWindow=windowBenchmark(options.guiRepeats);
catch failure
    report.HiddenWindow=failureRecord(failure);
end
report.AllCasesCompleted=all(strcmp({report.TablePreview.Status, ...
    report.ProgressObserver.Status,report.HiddenWindow.Status},'COMPLETED'));
writeBuildEvidence(options.outputFile,report);
assert(report.AllCasesCompleted,'mdemat:benchmark:ExperimentWindow', ...
    'An experiment-window benchmark failed; the JSON evidence retains its original error.');
end

function result=previewBenchmark(repetitions)
row=(1:200000).';
large=table(row,row/200000,sin(row/1000),mod(row,2)==0, ...
    'VariableNames',{'Iteration','Coordinate','Value','Accepted'});
small=large(1:200,:);original=large;
originalShape=size(large);inputMemory=whos('small','large');
[previewSmall,descriptionSmall]=mdemat.application.experiment.previewTable(small,200);
[previewLarge,descriptionLarge]=mdemat.application.experiment.previewTable(large,200);
assert(isequal(previewSmall,previewLarge)&&isequal(size(previewLarge),[200,width(large)]), ...
    'mdemat:benchmark:PreviewBound','Both table sizes must produce the same bounded display.');
previewMemory=whos('previewSmall','previewLarge');
secondsSmall=zeros(1,repetitions);secondsLarge=secondsSmall;
for index=1:repetitions
    if mod(index,2)
        secondsSmall(index)=timeit(@()mdemat.application.experiment.previewTable(small,200),1);
        secondsLarge(index)=timeit(@()mdemat.application.experiment.previewTable(large,200),1);
    else
        secondsLarge(index)=timeit(@()mdemat.application.experiment.previewTable(large,200),1);
        secondsSmall(index)=timeit(@()mdemat.application.experiment.previewTable(small,200),1);
    end
end
assert(isequal(size(large),originalShape)&&isequaln(large,original), ...
    'mdemat:benchmark:PreviewMutation','Previewing must preserve every original table value and its size.');
result=struct('Status','COMPLETED','SmallShape',size(small),'LargeShape',size(large), ...
    'SmallPreviewShape',size(previewSmall),'LargePreviewShape',size(previewLarge), ...
    'InputWhos',inputMemory,'PreviewWhos',previewMemory, ...
    'SmallSeconds',secondsSmall,'LargeSeconds',secondsLarge, ...
    'SmallStatistics',statistics(secondsSmall),'LargeStatistics',statistics(secondsLarge), ...
    'Descriptions',struct('Small',descriptionSmall,'Large',descriptionLarge), ...
    'SameDisplayedValues',true,'OriginalLargeTableUnchanged',true, ...
    'Scope','The first 200 rows are equal. Only their text previews are materialized; input rows outside the preview remain in the original typed table.');
end

function result=observerBenchmark(repetitions)
steps=100;without=progressWorkload(false,steps);with=progressWorkload(true,steps);
assert(without.AcceptedStep==steps&&with.AcceptedStep==steps&& ...
    without.Time==1&&with.Time==1&&strcmp(without.Status,with.Status), ...
    'mdemat:benchmark:ObservationMutation','Passive observation must retain accepted counts, time and terminal status.');
assert(with.ObserverEvents==steps+1&&with.LastObservedStep==steps&& ...
    with.LastObservedTime==1&&without.ObserverEvents==0&& ...
    without.ObservationErrors==0&&with.ObservationErrors==0, ...
    'mdemat:benchmark:ObservationDelivery','Every accepted state and the final report must be observed without errors.');
secondsWithout=zeros(1,repetitions);secondsWith=secondsWithout;
for index=1:repetitions
    if mod(index,2)
        secondsWithout(index)=timeit(@()progressWorkload(false,steps),1);
        secondsWith(index)=timeit(@()progressWorkload(true,steps),1);
    else
        secondsWith(index)=timeit(@()progressWorkload(true,steps),1);
        secondsWithout(index)=timeit(@()progressWorkload(false,steps),1);
    end
end
result=struct('Status','COMPLETED','Settings',struct('Level',0,'MemoryEnabled',false,'UpdateInterval',0), ...
    'WithoutObserver',without,'WithObserver',with,'WithoutSeconds',secondsWithout, ...
    'WithSeconds',secondsWith,'WithoutStatistics',statistics(secondsWithout), ...
    'WithStatistics',statistics(secondsWith),'MedianAdditionalSeconds',median(secondsWith)-median(secondsWithout), ...
    'Scope','Each invocation constructs one monitor, reports 100 identical accepted states, finishes it, and releases its optional scoped observer. The callback counts snapshots only; no GUI render or drawnow is included.');
end

function result=progressWorkload(observe,steps)
count=0;lastStep=NaN;lastTime=NaN;
scope=[];
try
    if observe,scope=mdemat.utils.analyze.observeProgress(@record);end
    monitor=mdemat.utils.analyze.ProgressMonitor( ...
        struct('Level',0,'MemoryEnabled',false,'UpdateInterval',0),initialTime=0,finalTime=1);
    monitor.phase("Work");
    for index=1:steps,monitor.accepted(index,index/steps);end
    report=monitor.finish('COMPLETED');
catch failure
    clear scope
    rethrow(failure);
end
% A persistent listener holds this nested callback's workspace. Explicitly
% break the scope before returning or throwing instead of relying on exit.
clear scope
result=struct('AcceptedStep',report.AcceptedStep,'Time',report.Time,'Status',report.Status, ...
    'ObserverEvents',count,'LastObservedStep',lastStep,'LastObservedTime',lastTime, ...
    'ObservationErrors',numel(report.ObservationErrors));
    function record(snapshot)
        count=count+1;lastStep=snapshot.AcceptedStep;lastTime=snapshot.Time;
    end
end

function result=windowBenchmark(repetitions)
creationSeconds=zeros(1,repetitions);closeSeconds=creationSeconds;
for index=1:repetitions
    started=tic;app=mdemat.application.experiment.ExperimentApp(visible="off");
    guard=onCleanup(@()closeWindow(app));
    drawnow;creationSeconds(index)=toc(started);
    figure=app.Figure;
    assert(strcmp(figure.Visible,'off'),'mdemat:benchmark:HiddenWindow','The benchmark window must remain hidden.');
    started=tic;app.close();drawnow;closeSeconds(index)=toc(started);
    assert(~isgraphics(figure)&&~isvalid(app), ...
        'mdemat:benchmark:WindowCleanup','An idle hidden window must release its figure and owner.');
    clear guard
end
result=struct('Status','COMPLETED','CreationSeconds',creationSeconds,'CloseSeconds',closeSeconds, ...
    'CreationStatistics',statistics(creationSeconds),'CloseStatistics',statistics(closeSeconds), ...
    'WindowCount',repetitions,'AllWindowsReleased',true, ...
    'Scope','Fixed serial hidden UI construction and close, with drawnow to process graphics. The first construction includes any MATLAB UI initialization; numerical solvers are not run.');
end

function closeWindow(app)
if isvalid(app),app.close();end
end
function result=statistics(samples)
result=struct('Count',numel(samples),'MinimumSeconds',min(samples), ...
    'MedianSeconds',median(samples),'MeanSeconds',mean(samples), ...
    'MaximumSeconds',max(samples),'StandardDeviationSeconds',std(samples));
end
function result=failureRecord(failure)
result=struct('Status','FAILED','Identifier',failure.identifier,'Message',failure.message, ...
    'Stack',failure.stack,'Report',getReport(failure,'extended','hyperlinks','off'));
end
