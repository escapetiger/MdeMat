function result=runDiscontinuousTransport(options,optionInfo)
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helper.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));


%% CONFIGURATION

% Data directory
dataDir = options.outputDirectory;

% Resolve every independent value before building mathematical callbacks.
d=options.dimension;
nx=options.resolution;if isscalar(nx),nx=repmat(nx,1,d);end
assert(numel(nx)==d,'mdemat:example:Resolution','Supply one resolution per physical coordinate.');
config=struct('nDims',d,'L',options.domainLength,'nx',nx, ...
    'xBasisOrder',options.degree+1,'xBasisType',char(options.xBasisType), ...
    'xBasisPattern',char(options.xBasisPattern),'verbose',options.verbose);
config.tFinal=options.finalTime;config.dt=options.dt;config.cfl=options.cfl;
assert(~isempty(config.dt)||~isempty(config.cfl),'mdemat:example:TimeStep','Specify dt or cfl; explicit dt takes precedence.');
config.ckptTimeStamps=options.ckptTimeStamps;config.ckptOverwrite=options.overwrite;
if strlength(options.outputDirectory)==0,config.ckptTimeStamps=[];else,config.ckptDir=char(options.outputDirectory);end
config.tSplitName='';config.tOdeIntName=char(options.integrator);
if options.integrator=="auto",config.tOdeIntName='sdirk2';end
config.schemeName=char(options.method);if options.method=="auto",config.schemeName='sldg';end

config.saveAsRef=options.saveAsRef;
config.xBBox=options.domainBounds;
config.omega=options.waveNumbers;
assert(all(isfinite(config.omega)),'mdemat:example:WaveNumber','The requested domain and modes must define finite wave numbers.');

config.advection=options.advection;if isscalar(config.advection),config.advection=repmat(config.advection,1,d);end
assert(numel(config.advection)==d,'mdemat:example:Advection','Supply one velocity per coordinate.');
config.ic=u0(config.omega);
config.bc=[];
if options.boundary=="inflow",config.bc=uExact(config.advection,config.omega);end
config.exact=uExact(config.advection,config.omega);
config.eId=sprintf('DA%d',d);

% Construct and configure scheme
switch config.schemeName
    case 'sldg'
        scheme = mdemat.application.hyperbolic.SldgScheme(config = config);
    case 'uwdg'
        scheme = mdemat.application.hyperbolic.UwdgScheme(config = config);
    otherwise
        error('mdemat:example:UnknownMethod', ...
            'This example supports uwdg or sldg; received %s.',string(config.schemeName));
end

%% SIMULATION SETUP

reference = struct('Status','NOT_REQUESTED','File','','AcceptedTime',[]);
refData = struct();
if strlength(options.referenceFile) > 0
    sample = mdemat.custom.execution.readStudySamples(options.referenceFile);
    [folder,stem] = fileparts(options.referenceFile);
    sourceReport = mdemat.utils.io.readRecord(fullfile(folder,stem+"_run.json"));
    if ~isfield(sourceReport,'Status') || ~strcmp(sourceReport.Status,'COMPLETED') || ...
            ~isfield(sourceReport,'Time') || ~isnumeric(sourceReport.Time) || ~isreal(sourceReport.Time) || ...
            ~isscalar(sourceReport.Time) || ~isfinite(sourceReport.Time) || ...
            abs(sourceReport.Time-config.tFinal) > 32*eps(max(abs([sourceReport.Time,config.tFinal])))
        error('mdemat:study:ReferenceTime','An explicit reference needs its completed report at the requested physical time.');
    end
    refData = sample.Values; refData.x = sample.Points;
    reference = struct('Status','VERIFIED_TIME','File',char(options.referenceFile),'AcceptedTime',sourceReport.Time);
end

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
% Default live observation is bounded before sampling; explicit PlotTimes
% requests retain every scientific frame and accepted-step interpolation.
plotOptions.Times = plotSchedule.RequestedTimes;
plotOptions.MaxFrameRate = options.frameRate;
plotOptions.DatasetTypes.('REF') = 'fixed';
plotOptions.FixedData.('REF') = mdemat.custom.execution.sampledDataset(refData);
if strcmp(reference.Status,'VERIFIED_TIME'),plotOptions.FixedData.REF.Time=reference.AcceptedTime;end
plotOptions.DatasetTypes.(scheme.getConfig('xId')) = 'numeric';

switch config.nDims
    case 1
        if options.plot, plotOptions.Modes{end+1} = '1d'; end
    case 2
        if options.plot, plotOptions.Modes{end+1} = '2d'; end
        if options.plot && options.meshType=="structured", plotOptions.Modes{end+1} = 'slice1d'; end
    case 3
        if options.plot, plotOptions.Modes{end+1} = 'points'; end
        %         plotOptions.Modes{end+1} = '3d';
        if options.plot && options.meshType=="structured", plotOptions.Modes{end+1} = 'slice1d'; end

end


scheme.setObservation('plot', plotOptions);
%% SIMULATION EXECUTION

xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,meshGrading=options.meshGrading,seed=options.meshSeed,resolutionScale=1);
state = mdemat.custom.execution.SpatialState(xDisc);
[state, runReport] = scheme.run(state);
result = mdemat.custom.execution.studyResult(scheme, state);
result.RunReport = runReport;
result.Reference = reference;
result.Research = optionInfo.Effective;
result.Solver = struct('Method',string(config.schemeName),'Class',string(class(scheme)), ...
    'Integrator',string(class(scheme.TDisc)));
result.MeshSelection = struct('Type',options.meshType, ...
    'Dimension',options.dimension,'Seed',options.meshSeed,'Grading',options.meshGrading);
plan = mdemat.common.fem.interiorSamplingPlan(state.XDisc, plotOptions.PointsPerDimension,closedCells=true);
points = plan.Coordinates;
values = struct();
names = fieldnames(plotOptions.Components);
for field = 1:numel(names)
    name = names{field}; ids = plotOptions.Components.(name);
    if isempty(ids) || ~isfield(state.Dofs,name),continue;end
    values.(name) = state.XDisc.eval(plan.Nodes,state.Dofs.(name)(:,ids));
end
result.Samples = struct('type', "mdemat.sampledStudy", 'schemaVersion', 1, ...
    'Points', points, 'Values', values);

%% SAVE
manifest=struct();
if strlength(options.outputDirectory)>0 || strlength(options.outputFile)>0
    if config.saveAsRef
        dataFile = sprintf('%s-REF.mat', scheme.getConfig('eId'));
    else
        dataFile = sprintf('%s-%s.mat', scheme.getConfig('eId'), scheme.getConfig('xId'));
    end
    dataPath = fullfile(dataDir, dataFile);
    if strlength(options.outputFile) > 0, dataPath = options.outputFile; end
    [folder, stem] = fileparts(dataPath);
    reportPath = fullfile(folder, string(stem)+"_run.json");
    if ~options.overwrite && (isfile(dataPath) || isfile(reportPath))
        error('mdemat:io:FileExists', 'Refusing to overwrite an existing study output.');
    end
    mdemat.utils.io.writeRecord(dataPath, result.Samples, createDirectory=true, overwrite=options.overwrite);
    mdemat.utils.io.writeRecord(reportPath, runReport, createDirectory=true, overwrite=options.overwrite);
    manifest=struct('SamplesFile',string(dataPath),'ReportFile',string(reportPath));
end

result=mdemat.common.execution.exampleResult("hyperbolic","benchmark",options.meshType, ...
    state=state,solution=state.Dofs,report=runReport,manifest=manifest, ...
    visualization=scheme.Observers.visualizer,details=result);
referenceSource=scheme.displayReferenceSource();
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

%% HELPER FUNCTIONS

end

function h = u0(omega)
h = @(x) u0Impl(x, omega);
end

function f = u0Impl(x, omega)
z = omega(:).' * x;
s = all((x <= 0.8) & (x >= 0.3), 1);
f = s .* sin(z) + (1 - s) .* (cos(z) - 1/2);
end

function h = uExact(c, omega)
h = @(x, varargin) uExactImpl(c, omega, x, varargin{:});
end

function f = uExactImpl(c, omega, x, options)
arguments
    c
    omega
    x
    options.t
end
z = mod(x - c(:) * options.t, 1);
s = all((z <= 0.8) & (z >= 0.3), 1);
z = omega(:).' * z;
f = s .* sin(z) + (1 - s) .* (cos(z) - 1/2);
end
