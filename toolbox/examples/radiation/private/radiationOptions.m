function options=radiationOptions(options,info)
%RADIATIONOPTIONS Resolve observation policy without patching numeric defaults.
arguments
    options (1,1) struct
    info (1,1) struct
end
options.write=strlength(options.outputDirectory)>0;options.beforeFigures=[];
assert(isscalar(options.resolution)||numel(options.resolution)==options.dimension, ...
    'mdemat:example:Resolution','Supply one resolution per physical coordinate.');
requiresBaseStep=~isfield(options,'numeric')||options.numeric;
assert(~requiresBaseStep||~isempty(options.dt)||~isempty(options.cfl),'mdemat:example:TimeStep', ...
    'Specify a positive dt or cfl; an explicit dt takes precedence.');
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
if options.dimension==1&&options.velocityReduction=="topology"
    for name=["microOrdinates","referenceMicroOrdinates"]
        if ~isfield(options,name),continue;end
        if ~ismember(name,string(info.OverrideKeys)),options.(name)=2;end
        assert(isscalar(options.(name))&&ismember(options.(name),[0,2]), ...
            'mdemat:example:AngularCounts','S^0 uses zero or two microscopic ordinates.');
    end
    if isfield(options,'macroModes'),assert(options.macroModes<=2,'mdemat:example:AngularCounts','S^0 has at most two independent modes.');end
    if isfield(options,'velocityPairs')&&~isempty(options.velocityPairs)
        assert(all(options.velocityPairs(:,1)<=2)&&all(ismember(options.velocityPairs(:,2),[0,2])), ...
            'mdemat:example:AngularCounts','One-dimensional topology uses at most two modes and zero/two microscopic ordinates.');
    end
end
for key=string(fieldnames(info.Effective)).'
    if isfield(options,key),info.Effective.(key)=options.(key);end
end
options.optionInfo=info;
end
