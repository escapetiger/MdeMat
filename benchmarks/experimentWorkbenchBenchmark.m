function report=experimentWorkbenchBenchmark(options)
%EXPERIMENTWORKBENCHBENCHMARK Serial source, window and retained-result timings.
%   R=experimentWorkbenchBenchmark(outputFile="outputs/workbench.json")
%   retains three raw warm samples per workload. Run in a fresh MATLAB
%   process, after tests have closed their workbenches. An existing MdeMat
%   workbench/queue timer is refused, never stopped by this benchmark.
%   First calls are reported separately, without clearing classes or caches.
%   Poisson is solved once with plot=false, outside all postprocessing times.
arguments
    options.resolution (1,2) double {mustBeInteger,mustBeFinite,mustBePositive} = [24,20]
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])} = "unstructured"
    options.outputFile (1,1) string = ""
    options.overwrite (1,1) logical = false
end
assert(isempty(workbenchTimers()),'mdemat:benchmark:WorkbenchBusy', ...
    'Close existing MdeMat workbenches and queued runs before this serial benchmark.');
baseline=findall(groot,'Type','figure');previous=get(groot,'CurrentFigure');
figureGuard=onCleanup(@()restoreCurrentFigure(previous)); %#ok<NASGU>
repetitions=3;

clock=tic;
[catalog,source]=mdemat.application.experiment.refreshExampleCatalog(force=true);
firstRefresh=toc(clock);
assert(~source.RequiresNewSession,'mdemat:benchmark:NewSessionRequired', ...
    'Loaded definitions differ from saved source; run this benchmark in a fresh MATLAB process.');
stamp=string(source.Stamp);warmRefresh=zeros(1,repetitions);forcedRefresh=warmRefresh;
for repetition=1:repetitions
    clock=tic;
    [~,unchanged]=mdemat.application.experiment.refreshExampleCatalog(source);
    warmRefresh(repetition)=toc(clock);
    assertUnchanged(unchanged,stamp);
    clock=tic;
    [~,checked]=mdemat.application.experiment.refreshExampleCatalog(unchanged,force=true);
    forcedRefresh(repetition)=toc(clock);
    assertUnchanged(checked,stamp);source=checked;
end

% The app starts its own source timer. Stop only this newly-created timer
% before yielding to graphics, so polling cannot contaminate another case.
% The normal app close must still delete it, including when already stopped.
[firstCreate,firstClose,firstTimers]=windowSample(baseline);
createSeconds=zeros(1,repetitions);closeSeconds=createSeconds;
timerCounts=zeros(repetitions,4);
for repetition=1:repetitions
    [createSeconds(repetition),closeSeconds(repetition),timerCounts(repetition,:)]=windowSample(baseline);
end

index=find(string({catalog.Id})=="poissonExample",1);
assert(~isempty(index),'mdemat:benchmark:PoissonMissing','The trusted Poisson entry is unavailable.');
definition=catalog(index);
parameters=struct('resolution',options.resolution,'meshType',options.meshType, ...
    'meshSeed',0,'plot',false,'outputDirectory',"",'overwrite',false);
request=mdemat.application.experiment.validateRequest(definition.Id,parameters);
assert(~request.Parameters.plot,'mdemat:benchmark:LivePlot','This workload must not enable live rendering.');
callerPath=path;pathGuard=onCleanup(@()path(callerPath)); %#ok<NASGU>
addpath(fileparts(definition.AbsolutePath),'-begin');
[~,entry]=fileparts(definition.AbsolutePath);
assert(strcmp(which(entry),char(definition.AbsolutePath)), ...
    'mdemat:benchmark:ExamplePath','Poisson must resolve to the trusted catalog source.');
% This is the original application entrypoint, not a synthetic field or
% timed solver callback. Keep its solve cost out of rendering measurements.
clock=tic;
result=feval(entry,resolution=options.resolution,meshType=options.meshType, ...
    meshSeed=0,plot=false,outputDirectory="",overwrite=false);
solveSeconds=toc(clock);
assert(isempty(result.Visualization),'mdemat:benchmark:LivePlot','plot=false unexpectedly produced a viewer.');
assertResources(baseline);
originalValues=result.Solution.Values;storage=whos('originalValues');

clock=tic;
presentation=mdemat.application.experiment.resultPresentation(result);
firstDescription=toc(clock);
viewIndex=find([presentation.Views.Kind]=="fdm",1);
assert(~isempty(viewIndex),'mdemat:benchmark:ResultView','The accepted Poisson field needs an explicit nodal view.');
descriptor=presentation.Views(viewIndex);
[firstPlot,firstRelease,firstPoints]=plotSample(result,descriptor,baseline);
descriptionSeconds=zeros(1,repetitions);plotSeconds=descriptionSeconds;
releaseSeconds=descriptionSeconds;points=descriptionSeconds;
for repetition=1:repetitions
    clock=tic;
    retained=mdemat.application.experiment.resultPresentation(result);
    descriptionSeconds(repetition)=toc(clock);
    assert(isequaln(retained,presentation),'mdemat:benchmark:PresentationChanged', ...
        'Describing unchanged accepted values must be deterministic.');
    [plotSeconds(repetition),releaseSeconds(repetition),points(repetition)]=plotSample(result,descriptor,baseline);
    assert(isequaln(result.Solution.Values,originalValues),'mdemat:benchmark:AcceptedValuesChanged', ...
        'Postprocessing must not modify the accepted numerical values.');
end
assert(all(points==firstPoints),'mdemat:benchmark:SampleCount','Warm displays must retain the same sample count.');
assertResources(baseline);
[~,finalSource]=mdemat.application.experiment.refreshExampleCatalog(source,force=true);
assertUnchanged(finalSource,stamp);

report=struct('Schema','MdeMat.experimentWorkbenchBenchmark','Version','1.0.0', ...
    'GeneratedAtUTC',char(datetime('now',TimeZone='UTC',Format="yyyy-MM-dd'T'HH:mm:ss'Z'")), ...
    'SourceStamp',stamp,'Environment',struct('MATLAB',version,'Release',version('-release'), ...
    'Computer',computer,'Architecture',computer('arch'),'ThreadLimit',maxNumCompThreads(), ...
    'JVM',usejava('jvm'),'Desktop',usejava('desktop')), ...
    'Input',struct('Example',definition.Id,'Parameters',request.Parameters,'Repetitions',repetitions, ...
    'RetainedValueShape',size(originalValues),'RetainedValueClass',class(originalValues), ...
    'RetainedValuePayloadBytes',storage.bytes,'Points',firstPoints,'Visible','off'), ...
    'Refresh',struct('FirstForceSeconds',firstRefresh,'WarmUnchanged',timings(warmRefresh), ...
    'WarmForceContentCheck',timings(forcedRefresh),'SameStampVerified',true), ...
    'Window',struct('FirstCreateSeconds',firstCreate,'FirstCloseSeconds',firstClose, ...
    'FirstTimerCounts',firstTimers,'WarmCreate',timings(createSeconds),'WarmClose',timings(closeSeconds), ...
    'WarmTimerCounts',timerCounts,'TimerColumns',{{'Service','LegacySourceRefresh','LegacyWorkbenchRefresh','QueuedExperiment'}}, ...
    'FiguresAndNamedTimersReclaimed',true), ...
    'Postprocess',struct('SolveSecondsOutsidePostprocessing',solveSeconds, ...
    'FirstDescriptionSeconds',firstDescription,'FirstPlotSeconds',firstPlot,'FirstReleaseSeconds',firstRelease, ...
    'WarmDescription',timings(descriptionSeconds),'WarmPlot',timings(plotSeconds), ...
    'WarmRelease',timings(releaseSeconds),'RawPoints',points,'AcceptedValuesUnchanged',true), ...
    'FirstCallScope','First invocation in this benchmark only; no caches or classes were cleared. Run a fresh MATLAB process for process-cold measurements.', ...
    'TimingScope','Three sequential tic/toc samples after the separate first call; no concurrent workbench. Window create includes stopping its own timer and drawnow; plot includes field reconstruction, figure creation and drawnow. Release includes resource closure and drawnow. Poisson solve, source assertions and value/resource oracles are outside postprocessing timings.', ...
    'MemoryScope','whos payload of the retained numeric solution only; no process peak or allocation measurement.', ...
    'ComparisonScope','Compare matching source identities, parameters, MATLAB, machine, threads and graphics environment in separate processes. No mathematical speedup or hardware timing threshold is asserted.', ...
    'OraclesPassed',true,'TimingAssertion',false,'PeakMemoryMeasured',false);
assert(mdemat.utils.base.isPlainValue(report),'mdemat:benchmark:PlainReport','The benchmark record must contain plain values only.');
if strlength(options.outputFile)>0
    mdemat.utils.io.writeRecord(options.outputFile,report,createDirectory=true,overwrite=options.overwrite);
end
end

function summary=timings(raw)
summary=struct('RawSeconds',raw,'MedianSeconds',median(raw),'MinimumSeconds',min(raw),'MaximumSeconds',max(raw));
end

function assertUnchanged(state,stamp)
assert(string(state.Stamp)==stamp&&~state.Changed&&~state.RequiresNewSession, ...
    'mdemat:benchmark:SourceChanged','Saved/loaded source changed during the workload; reject these timing samples.');
end

function [createSeconds,closeSeconds,counts]=windowSample(baseline)
assertResources(baseline);
clock=tic;
app=mdemat.experiments(visible="off");guard=onCleanup(@()closeApp(app));
timers=workbenchTimers();counts=zeros(1,4);names=timerNames();
for index=1:numel(names),counts(index)=nnz(strcmp({timers.Name},names{index}));end
assert(isequal(counts,[1,0,0,0]),'mdemat:benchmark:WindowTimers','An idle window must own exactly its unified service timer.');
stop(timers);drawnow;createSeconds=toc(clock);
created=setdiff(findall(groot,'Type','figure'),baseline);
assert(isscalar(created)&&isequal(created,app.Figure), ...
    'mdemat:benchmark:WindowFigures','A hidden workbench must create only its own Figure.');
clock=tic;app.close();drawnow;closeSeconds=toc(clock);clear guard
assertResources(baseline);
end

function [plotSeconds,releaseSeconds,points]=plotSample(result,descriptor,baseline)
assertResources(baseline);
clock=tic;
view=mdemat.application.experiment.plotResultView(result,descriptor,visible="off");
guard=onCleanup(@()releasePlot(view));drawnow;plotSeconds=toc(clock);
assert(numel(view.Figures)==1&&isgraphics(view.Figures(1),'figure'), ...
    'mdemat:benchmark:PlotFigures','One result view must own one valid Figure.');
points=view.Points;
clock=tic;releasePlot(view);drawnow;releaseSeconds=toc(clock);clear guard
assertResources(baseline);
end

function assertResources(baseline)
assert(isempty(workbenchTimers()),'mdemat:benchmark:TimerLeak','A workbench source/refresh/queue timer remains.');
current=findall(groot,'Type','figure');
assert(isempty(setdiff(current,baseline))&&isempty(setdiff(baseline,current)), ...
    'mdemat:benchmark:FigureLeak','The workload must restore the exact original Figure set.');
end

function values=workbenchTimers()
values=timerfindall();if isempty(values),return;end
values=values(ismember(string({values.Name}),string(timerNames())));
end

function names=timerNames()
names={'MdeMat workbench service','MdeMat source refresh','MdeMat workbench refresh','MdeMat experiment'};
end

function closeApp(app)
if isvalid(app),app.close();end
end

function releasePlot(view)
if ~isempty(view.Session)&&isvalid(view.Session),view.Session.finalize(force=true);end
delete(view.Figures(isgraphics(view.Figures)));
end

function restoreCurrentFigure(previous)
if isempty(previous)||isgraphics(previous,'figure'),set(groot,'CurrentFigure',previous);end
end
