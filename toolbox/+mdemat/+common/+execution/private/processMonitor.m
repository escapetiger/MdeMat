function tracker = processMonitor(runtime, interval, workPhase)
%PROCESSMONITOR Reuse value-only telemetry; an omitted patch creates nothing.
tracker=[];
mdemat.utils.analyze.mustBeProgressSource(runtime);
phases=["Preparation","Solve","Advance","Finish","Assessment", ...
    "Observation","Checkpoint","Release","Reporting","Other"];
if mdemat.utils.analyze.isProgressMonitor(runtime)
    runtime.bindRun(phases,workPhase,interval);
    tracker=runtime;return
end
if isempty(fieldnames(runtime)),return;end
if isempty(interval)
    tracker=mdemat.utils.analyze.ProgressMonitor(runtime,phases=phases,workPhase=workPhase);
else
    tracker=mdemat.utils.analyze.ProgressMonitor(runtime,phases=phases,workPhase=workPhase, ...
        initialTime=interval(1),finalTime=interval(2));
end
end
