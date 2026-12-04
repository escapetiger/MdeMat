function result=runHeatStudy(options,optionInfo)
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
if options.integrator=="auto",config.tOdeIntName='sdirk3';end
config.schemeName='ldg';config.xPenaltyType=options.xPenaltyType;
config.xBBox=options.domainBounds;
config.omega=options.waveNumbers;
assert(all(isfinite(config.omega)),'mdemat:example:WaveNumber','The requested domain and modes must define finite wave numbers.');
config.diffusion=options.diffusion;
if isempty(config.diffusion)
    if d==1,config.diffusion=.1;
    elseif d==2,config.diffusion=[.05,-.02;-.02,.05];
    else
        config.diffusion=[.05,0,.01;0,.06,.01;.01,.01,.07];
    end
end
if isscalar(config.diffusion),valid=config.diffusion>0;
else,valid=isequal(size(config.diffusion),[d,d])&&norm(config.diffusion-config.diffusion.','fro')<=32*eps(norm(config.diffusion,'fro'));
    if valid,[~,flag]=chol(config.diffusion);valid=flag==0;end
end
assert(valid,'mdemat:example:Diffusion','Diffusion must be positive scalar or a symmetric positive definite dimension-by-dimension tensor.');
if options.dataPreset=="rest"
    config=rmfield(config,'omega');config.ic=@(X)zeros(1,size(X,2));config.bc=[];
    config.eId=sprintf('IHA%d',d);
    if options.boundary=="dirichlet",config.bc=@(X,varargin)restBoundary(X,options.domainBounds,varargin{:});end
else
    config.lambda=config.omega*config.diffusion*config.omega.';
    assert(isfinite(config.lambda)&&config.lambda>0,'mdemat:example:DiffusionRate','The requested tensor and wave numbers must define a positive finite decay rate.');
    config.ampl=options.amplitude;
    config.ic=u0(config.omega,config.ampl);config.bc=[];
    config.exact=uExact(config.lambda,config.omega,config.ampl);config.eId=sprintf('PA%d',d);
    if options.boundary=="dirichlet",config.bc=config.exact;config.eId=sprintf('DA%d',d);end
end

% Construct and configure scheme
switch config.schemeName
    case 'ldg'
        scheme = mdemat.application.parabolic.LdgScheme(config = config);
    otherwise
        error('mdemat:example:UnknownMethod', ...
            'This example supports ldg; received %s.',string(config.schemeName));
end

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
% Default live observation is bounded before sampling; explicit PlotTimes
% requests retain every scientific frame and accepted-step interpolation.
plotOptions.Times = plotSchedule.RequestedTimes;
plotOptions.MaxFrameRate = options.frameRate;
if options.dataPreset~="rest",plotOptions.DatasetTypes.('REF') = 'exact';end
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
        meshType=options.meshType,seed=options.meshSeed,resolutionScale=0.5);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
else
    %< Mesh initialization
    xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,seed=options.meshSeed,resolutionScale=1);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
end

% Keep the scientific error scope and actual controls with each returned table.
keys = fieldnames(result);
for index = 1:numel(keys)
    result.(keys{index}).Properties.UserData.ErrorScope = 'Combined spatial and temporal error; use independent time refinement to isolate time error';
    result.(keys{index}).Properties.UserData.Options = optionInfo.Effective;
    result.(keys{index}).Properties.UserData.MeshSelection = struct( ...
        'Type',options.meshType,'Dimension',options.dimension,'Seed',options.meshSeed);
    result.(keys{index}).Properties.UserData.ModelConfiguration = ...
        scheme.modelIdentity();
end

% Persist readable errors and their exact scientific identities separately.
manifest=struct();
if strlength(options.outputDirectory)>0
    directory = mdemat.utils.environment.outputDirectory("parabolic_heatStudy", ...
        options.outputDirectory);
    manifest=mdemat.custom.execution.writeStudyTables(directory, result, report=studyReport, ...
        metadata=struct('Study', 'parabolic/heatStudy'), overwrite=options.overwrite);
end

solverInfo=struct('Method',string(config.schemeName),'Class',string(class(scheme)), ...
    'Integrator',string(class(scheme.TDisc)));
details=struct('Options',optionInfo,'Solver',solverInfo);
details.DisplayResolution=scheme.Observation.Plot.PointsPerDimension;
result=mdemat.common.execution.exampleResult("parabolic","accuracy",""+options.meshType, ...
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

function h = uExact(lambda, omega, ampl)
h = @(x, varargin) uExactImpl(lambda, omega, ampl, x, varargin{:});
end

function f = uExactImpl(lambda, omega, ampl, x, options)
arguments
    lambda
    omega
    ampl
    x
    options.t
end
z = omega(:).' * x;
f = exp(-lambda * options.t) * (ampl(1) * cos(z) + ampl(2) * sin(z));
end

function value=restBoundary(X,bounds,options)
arguments
    X
    bounds
    options.t
end
lower=reshape(bounds(1:2:end),[],1);value=double(any(X==lower,1));
end
