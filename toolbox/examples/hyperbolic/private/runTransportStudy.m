function result=runTransportStudy(options,optionInfo)
plotSchedule=mdemat.application.experiment.observationPlan(options);
% Shared execution for one physical equation; public options were resolved once.
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helper.
addpath(fileparts(fileparts(fileparts(mfilename('fullpath')))));


%% CONFIGURATION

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
config.xBBox=options.domainBounds;
config.omega=options.waveNumbers;
assert(all(isfinite(config.omega)),'mdemat:example:WaveNumber','The requested domain and modes must define finite wave numbers.');
config.advection=options.advection;if isscalar(config.advection),config.advection=repmat(config.advection,1,d);end
assert(numel(config.advection)==d,'mdemat:example:Advection','Supply one velocity per coordinate.');
config.ampl=options.amplitude;
config.ic=u0(config.omega,config.ampl);config.bc=[];
config.exact=uExact(config.advection,config.omega,config.ampl);
config.eId=sprintf('PA%d',d);
if options.boundary=="inflow",config.bc=config.exact;config.eId=sprintf('DA%d',d);end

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

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
% Default live observation is bounded before sampling; explicit PlotTimes
% requests retain every scientific frame and accepted-step interpolation.
plotOptions.Times = plotSchedule.RequestedTimes;
plotOptions.MaxFrameRate = options.frameRate;
plotOptions.DatasetTypes.('REF') = 'exact';
plotOptions.DatasetTypes.(scheme.getConfig('xId')) = 'numeric';

switch config.nDims
    case 1
        if options.plot, plotOptions.Modes{end+1} = '1d'; end
    case 2
        if options.plot, plotOptions.Modes{end+1} = '2d'; end
        if options.plot && options.meshType=="structured", plotOptions.Modes{end+1} = 'slice1d'; end
    case 3
        if options.plot, plotOptions.Modes{end+1} = 'points'; end
        % plotOptions.Modes{end+1} = '3d';
        if options.plot && options.meshType=="structured", plotOptions.Modes{end+1} = 'slice1d'; end
end

% Configure analyzer
analysisOptions = scheme.Observation.Analysis;
analysisOptions.NLevels = options.levels;
if options.experiment=="simulation",analysisOptions.NLevels=1;end
analysisOptions.PointsPerDimension = options.analysisPoints;
scheme.setObservation('plot', plotOptions);
scheme.setObservation('analysis', analysisOptions);


%% SIMULATION EXECUTION

if isempty(fieldnames(analysisOptions.Exacts))
    %< Mesh initialization
    xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,meshGrading=options.meshGrading,seed=options.meshSeed,resolutionScale=0.5);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
else
    %< Mesh initialization
    xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,meshGrading=options.meshGrading,seed=options.meshSeed,resolutionScale=1);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
end

% Keep the scientific error scope and actual controls with each returned table.
keys = fieldnames(result);
for index = 1:numel(keys)
    result.(keys{index}).Properties.UserData.ErrorScope = 'Combined spatial and temporal error; use independent time refinement to isolate time error';
    result.(keys{index}).Properties.UserData.Options = optionInfo.Effective;
    result.(keys{index}).Properties.UserData.MeshSelection = struct( ...
        'Type',options.meshType,'Dimension',options.dimension,'Seed',options.meshSeed,'Grading',options.meshGrading);
    result.(keys{index}).Properties.UserData.ModelConfiguration = ...
        scheme.modelIdentity();
end

% Persist readable errors and their exact scientific identities separately.
manifest=struct();
if strlength(options.outputDirectory)>0
    directory = mdemat.utils.environment.outputDirectory("hyperbolic_transportStudy", ...
        options.outputDirectory);
    manifest=mdemat.custom.execution.writeStudyTables(directory, result, report=studyReport, ...
        metadata=struct('Study', 'hyperbolic/transportStudy'), overwrite=options.overwrite);
end

solverInfo=struct('Method',string(config.schemeName),'Class',string(class(scheme)), ...
    'Integrator',string(class(scheme.TDisc)));
details=struct('Options',optionInfo,'Solver',solverInfo, ...
    'MeshSelection',struct('Type',options.meshType,'Dimension',options.dimension, ...
    'Seed',options.meshSeed,'Grading',options.meshGrading));
details.DisplayResolution=scheme.Observation.Plot.PointsPerDimension;
result=mdemat.common.execution.exampleResult("hyperbolic","accuracy",""+options.meshType, ...
    state=state,solution=state.Dofs,tables=result,report=studyReport,manifest=manifest, ...
    visualization=scheme.Observers.visualizer,details=details);
referenceSource=scheme.displayReferenceSource();
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

%% HELPER FUNCTIONS

end

function h = u0(omega, ampl)
h = @(x) u0Impl(x, omega, ampl);
end

function f = u0Impl(x, omega, ampl)
z = omega(:).' * x;
f = ampl(1) * cos(z) + ampl(2) * sin(z);
end

function h = uExact(c, omega, ampl)
h = @(x, varargin) uExactImpl(c, omega, ampl, x, varargin{:});
end

function f = uExactImpl(c, omega, ampl, x, options)
arguments
    c
    omega
    ampl
    x
    options.t
end
z = omega(:).' * (x - c(:) * options.t);
f = ampl(1) * cos(z) + ampl(2) * sin(z);
end
