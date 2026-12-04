function tracker = runtimeReport(settings,options)
%RUNTIMEREPORT Construct the actual controller-specific observation owner.
%   RunProgressMonitor preserves the generic lifecycle and specializes only
%   value report metadata. It never holds a numerical State or integrator.
arguments
    settings (1,1) {mdemat.utils.analyze.mustBeProgressSource}
    options.initialTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
    options.finalTime double {mustBeScalarOrEmpty,mustBeFinite,mustBeReal} = []
    options.scheme (1,1) string = ""
    options.integrator (1,1) string = ""
    options.clock = []
    options.memorySampler = @mdemat.utils.analyze.memorySnapshot
end
if mdemat.utils.analyze.isProgressMonitor(settings)
    assert(isempty(options.clock) && isequal(options.memorySampler,@mdemat.utils.analyze.memorySnapshot), ...
        'mdemat:execution:InvalidProgress', ...
        'Configure a supplied monitor sampling policy on that actual object.');
    if isempty(options.initialTime) && isempty(options.finalTime),interval=settings.interval();
    else
        assert(~isempty(options.initialTime) && ~isempty(options.finalTime), ...
            'mdemat:execution:RuntimeTimeBinding','Both declared run endpoints are required.');
        interval=[options.initialTime,options.finalTime];
    end
    tracker=settings;
    if isa(tracker,'mdemat.custom.execution.RunProgressMonitor')
        tracker.bindController(options.scheme,options.integrator,interval);
    else
        tracker.bindRun(["Initialization","PreStep","Integration","PostStep","Visualization", ...
            "Analysis","Checkpoint","Finalization","Reporting","Other"],"Integration",interval);
    end
    return
end
tracker=mdemat.custom.execution.RunProgressMonitor(settings, ...
    initialTime=options.initialTime,finalTime=options.finalTime,scheme=options.scheme, ...
    integrator=options.integrator,clock=options.clock,memorySampler=options.memorySampler);
end
