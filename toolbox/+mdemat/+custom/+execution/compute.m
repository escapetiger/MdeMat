function result = compute(scheme, state, options)
%COMPUTE Run the method owner through the common accepted-step process.
%   Numerical finalize is always executed at a completed horizon. No figure,
%   file or telemetry is created by default. preStep/step/postStep preserve
%   the owner's CFL policy, coupled updates, filters and accepted history.
%   The returned state is a borrowed mutable workspace, not a snapshot.
arguments
    scheme mdemat.custom.execution.MolScheme
    state mdemat.custom.execution.State
    options.observe = []
    options.callback = []
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource} = struct()
    options.maxSteps (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeInteger} = 1000000
    options.resume (1,1) logical = false
end
for name={'observe','callback'}
    fn=options.(name{1});
    assert(isempty(fn)||isa(fn,'function_handle')&&isscalar(fn), ...
        'MdeMat:Execution:InvalidCallback','%s must be empty or a scalar function handle.',name{1});
end
runGuard=scheme.executionScope(); %#ok<NASGU>
clock=tic;tracker=[];runtime=struct();
if mdemat.utils.analyze.hasProgress(options.runtime)
    tracker=scheme.runtimeReporter(options.runtime,integrator=class(scheme.TDisc));
    if mdemat.utils.analyze.isProgressMonitor(options.runtime)
        runtime=options.runtime.settings();
    else
        runtime=mdemat.utils.analyze.progressSettings(options.runtime);
    end
end
try
    [state,run]=evolveScheme(scheme,state,resume=options.resume, ...
        maxSteps=options.maxSteps,observe=options.observe,callback=options.callback, ...
        tracker=tracker,bindTime=~isempty(tracker));
    result=struct('schemaVersion',1,'state',state,'times',run.Times, ...
        'observations',{run.Observations},'diagnostics',state.History, ...
        'execution',struct('steps',run.Execution.AcceptedSteps,'elapsedSeconds',toc(clock), ...
        'scheme',class(scheme),'integrator',class(scheme.TDisc), ...
        'completed',strcmp(run.Execution.Status,'COMPLETED'),'resumed',options.resume));
    if ~isempty(tracker)
        result.execution.runtime=completeRun(scheme,tracker,[],state,run.Execution.Status,[],runtime);
    end
catch failure
    if ~isempty(tracker)
        if mdemat.common.execution.isStopped(failure)
            report=completeRun(scheme,tracker,[],state,'PARTIAL',[],runtime);
            control=mdemat.common.execution.currentControl();
            if ~isempty(control),control.recordProcess(report,state);end
        else
            completeRun(scheme,tracker,[],state,'FAILED',failure,runtime);
        end
    end
    rethrow(failure);
end
end
