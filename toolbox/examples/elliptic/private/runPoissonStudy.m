function result=runPoissonStudy(options,optionInfo)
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
config.schemeName=char(options.method);if options.method=="auto",config.schemeName='ldg';end
config.xPenaltyType=options.xPenaltyType;config.hasAuxiliaryVariable=true;
config.xBBox=options.domainBounds;
config.omega=options.waveNumbers;
assert(all(isfinite(config.omega)),'mdemat:example:WaveNumber','The requested domain and modes must define finite wave numbers.');
config.force=force(config.omega);
config.exact=struct('U',uExact(config.omega,options.dataPreset),'Q',qExact(config.omega,options.dataPreset));
config.bc=[];config.eId=sprintf('PA%d',d);
if options.boundary=="dirichlet",config.bc=config.exact.U;config.eId=sprintf('DA%d',d);end

% Construct and configure scheme
switch config.schemeName
    case 'pdg'
        % This shared configuration also serves LDG. Its auxiliary-output
        % flag is not a parameter of the primal-only PDG formulation.
        if isfield(config,'hasAuxiliaryVariable'),config=rmfield(config,'hasAuxiliaryVariable');end
        scheme = mdemat.application.elliptic.PdgScheme(config = config);
    case 'ldg'
        scheme = mdemat.application.elliptic.LdgScheme(config = config);
    otherwise
        error('mdemat:example:UnknownMethod', ...
            'This example supports pdg or ldg; received %s.',string(config.schemeName));
end

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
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


%% SIMULATION

if isempty(fieldnames(analysisOptions.Exacts))
    xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,seed=options.meshSeed,resolutionScale=0.5);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
else
    xDisc = mdemat.application.discretizeBox(scheme.Config, ...
        meshType=options.meshType,seed=options.meshSeed,resolutionScale=1);
    state = mdemat.custom.execution.SpatialState(xDisc);
    [state, result, studyReport] = scheme.converge(state);
end

% Keep the scientific error scope and actual controls with each returned table.
keys = fieldnames(result);
for index = 1:numel(keys)
    result.(keys{index}).Properties.UserData.ErrorScope = 'Spatial discretization error';
    result.(keys{index}).Properties.UserData.Options = optionInfo.Effective;
    result.(keys{index}).Properties.UserData.MeshSelection = struct( ...
        'Type',options.meshType,'Dimension',options.dimension,'Seed',options.meshSeed);
    result.(keys{index}).Properties.UserData.ModelConfiguration = ...
        scheme.modelIdentity();
end

% Persist readable errors and their exact scientific identities separately.
manifest=struct();
if strlength(options.outputDirectory)>0
    directory = mdemat.utils.environment.outputDirectory("elliptic_poissonStudy", ...
        options.outputDirectory);
    manifest=mdemat.custom.execution.writeStudyTables(directory, result, report=studyReport, ...
        metadata=struct('Study', 'elliptic/poissonStudy'), overwrite=options.overwrite);
end

solverInfo=struct('Method',string(config.schemeName),'Class',string(class(scheme)));
details=struct('Options',optionInfo,'Solver',solverInfo);
details.DisplayResolution=scheme.Observation.Plot.PointsPerDimension;
result=mdemat.common.execution.exampleResult("elliptic","accuracy",""+options.meshType, ...
    state=state,solution=state.Dofs,tables=result,report=studyReport,manifest=manifest, ...
    visualization=scheme.Observers.visualizer,details=details);
referenceSource=scheme.displayReferenceSource();
result=mdemat.application.experiment.captureReferenceResult(result,source=referenceSource);
result.Details.Options=optionInfo;

%% HELPER FUNCTIONS

end

function h = uExact(omega,preset)
h = @(x) uExactImpl(omega, x,preset);
end

function f = uExactImpl(omega, x,preset)
z = omega(:).' * x;
f = sin(z);
if preset=="affine-sine",f=sin(z)+0.1+0.2*z;end
end

function h = qExact(omega,preset)
h = @(x) qExactImpl(omega, x,preset);
end

function f = qExactImpl(omega, x,preset)
z = omega(:).' * x;
f = omega(:) .* cos(z);
if preset=="affine-sine",f=omega(:).*(cos(z)+0.2);end
end

function h = force(omega)
h = @(x) forceImpl(omega, x);
end

function f = forceImpl(omega, x)
z = omega(:).' * x;
f = omega(:).' * omega(:) * sin(z);
end
