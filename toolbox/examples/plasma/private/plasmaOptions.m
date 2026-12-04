function options=plasmaOptions(options,info)
%PLASMAOPTIONS Validate coupled controls before deriving any model closures.
% Explicit scans retain their complete numerical defaults; shortening a
% reference space or time horizon could change the mathematical experiment.
arguments
    options (1,1) struct
    info (1,1) struct
end
options.write=strlength(options.outputDirectory)>0;options.beforeFigures=[];
for name=["checkpointTimes","plotTimes"]
    times=options.(name);
    tolerance=0;
    if options.finalTime>0,tolerance=32*eps(abs(options.finalTime));end
    times(abs(times-options.finalTime)<=tolerance)=options.finalTime;
    assert(isempty(times)||all(diff(times)>0), 'mdemat:example:ObservationTimes', ...
        '%s must be strictly increasing.',name);
    % Plot nodes beyond the terminal time remain explicit unreached requests.
    % Checkpoints, unlike observations, must belong to this run.
    if name=="checkpointTimes"&&any(times>options.finalTime)
        assert(~ismember(name,string(info.OverrideKeys)), 'mdemat:example:ObservationTimes', ...
            '%s must not exceed finalTime.',name);
        times=times(times<=options.finalTime);
    end
    options.(name)=times;
end
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
if isfield(options,'resolution')
    assert(isscalar(options.resolution)&&mod(options.resolution,2)==0, ...
        'mdemat:example:PlasmaResolution','Plasma resolution labels must be positive even integers (twice the interval-cell count).');
end
assert(options.velocityBounds(1)<options.velocityBounds(2), ...
    'mdemat:example:VelocityBounds','velocityBounds must be strictly increasing.');
if isempty(options.splitting)
    assert(numel(options.integrators)==1,'mdemat:example:IntegratorLayout', ...
        'An unsplit plasma algorithm needs one integrator.');
else
    assert(numel(options.integrators)==2&&ismember(lower(options.integrators(2)),["be","sdirk2"]), ...
        'mdemat:example:IntegratorLayout','Split APDGHS needs two integrators; its nonlinear factor supports be or sdirk2.');
end
if isfield(options,'dt')
    assert(~isempty(options.dt)||~isempty(options.cfl),'mdemat:example:TimeStep', ...
        'Specify a positive dt or cfl; an explicit dt takes precedence.');
end
if isfield(options,'tau0'),assert(all(isfinite(options.tau0)|options.tau0==Inf), ...
        'mdemat:example:CollisionTime','tau0 permits positive collision times and the collisionless Inf limit.');end
if isfield(options,'tau0Levels'),assert(all(isfinite(options.tau0Levels)|options.tau0Levels==Inf), ...
        'mdemat:example:CollisionLevels','tau0Levels permits finite base-10 exponents or Inf.');end
if isfield(options,'modelVariant')&&contains(options.modelVariant,"ts")
    assert(options.modes>=3,'mdemat:example:TwoStreamModes','Two-stream data require at least three Hermite modes.');
end
for key=string(fieldnames(info.Effective)).'
    if isfield(options,key),info.Effective.(key)=options.(key);end
end
options.optionInfo=info;
end
