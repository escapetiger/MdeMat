function result = radiationConvergenceStudy(options)
%RADIATIONCONVERGENCESTUDY Radiation study with explicit mesh and output policy.
%   R=radiationConvergenceStudy(meshType="unstructured",meshSeed=7,plot=true)
%   executes the actual physical model on a simplicial mesh. Defaults retain
%   the original structured research model and parameter scans, with figures
%   and exports disabled. outputDirectory enables files; overwrite permits
%   replacement.
%   All controls use named options; configFile selects a data-only preset.
%   R.Details.Cases contains every executed scan, while R.State is the final
%   accepted workspace. See the radiation examples README for the model.

arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.checkpointPrefix (1,1) string
    options.checkpointPostfix (1,1) string
    options.checkpointFigureName (1,1) string
    options.configFile (1,1) string
    options.dimension (1,1) double {mustBeMember(options.dimension,1:3)}
    options.modelVariant (1,1) string {mustBeMember(options.modelVariant,["diffusive","freeTransport"])}
    options.decayRate (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.velocityReduction (1,1) string {mustBeMember(options.velocityReduction,["topology","symmetry"])}
    options.domainLength (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
    options.integrator (1,1) string
    options.cfl double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.verbosity (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.checkpointTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.frameRate (1,1) double {mustBeReal,mustBePositive}
    options.basisType (1,1) string {mustBeMember(options.basisType,["modal","nodal"])}
    options.basisPattern (1,1) string {mustBeMember(options.basisPattern,["P","Q"])}
    options.penaltyType (2,2) cell
    options.epsilon (1,:) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.decomposition (1,1) string {mustBeMember(options.decomposition,["","partial","full"])}
    options.timeScale (1,1) double {mustBeReal,mustBeFinite}
    options.scatteringScale (1,1) double {mustBeReal,mustBeFinite}
    options.absorptionScale (1,1) double {mustBeReal,mustBeFinite}
    options.useFilter (1,1) logical
    options.filterType (1,1) string {mustBeMember(options.filterType,["","rot","exp"])}
    options.filterStrength (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeLessThanOrEqual(options.filterStrength,1)}
    options.filterOrder (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.filterCutoff (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeLessThanOrEqual(options.filterCutoff,1)}
    options.filterCollisionRate (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.usePositivityLimiter (1,1) logical
    options.positivityLimiterType (1,1) string {mustBeMember(options.positivityLimiterType,["cutoff","zhang_shu"])}
    options.orders (1,:) double {mustBeInteger,mustBeGreaterThanOrEqual(options.orders,1),mustBeLessThanOrEqual(options.orders,3),mustBeFinite,mustBeNonempty}
    options.levels (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.macroModes (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.microOrdinates (1,:) double {mustBeInteger,mustBeFinite,mustBeNonnegative,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
options = radiationOptions(options,optionInfo);
cases = {};

study=struct('Epsilon',options.epsilon,'NLevels',options.levels,'Orders',options.orders);
validateattributes(study.Orders,{'numeric'},{'vector','nonempty','integer','>=',1,'<=',3});
options.levels = study.NLevels;
assert(isscalar(study.NLevels) && isfinite(study.NLevels) && study.NLevels>=1 && study.NLevels==fix(study.NLevels), ...
    'mdemat:examples:StudyLevels','NLevels must be a positive integer.');
state = []; result = [];

%==========================================================================
% FileName: radiationConvergenceStudy
% Author: Yi CAI
% Description:
%   Convergence test for radiation transport.
%==========================================================================


%% EXECUTION

% Common configuration file
config = radiationConfig(options);

% Problem setup
suffix='ds';if options.modelVariant=="freeTransport",suffix='ft';end
reduction='t';if options.velocityReduction=="symmetry",reduction='s';end
config.id=sprintf('ex01_%dd%s_%s',options.dimension,reduction,suffix);


% Resolve geometry before its equilibrium normalization and model data.
config.nDims=options.dimension;config.vDimReduction=char(options.velocityReduction);

% Equilibrium
if config.nDims == 1
    config.E = 1 / 2;
elseif config.nDims == 2 && strcmpi(config.vDimReduction, 'topology')
    config.E = 1 / (2*pi);
else
    config.E = 1 / (4*pi);
end

% Spatial domain [-L, L]^d
config.L=options.domainLength;
config.xBBox = repmat([-config.L, config.L], 1, config.nDims); % Spatial bounding box
config.nx=axisCounts(options.resolution,config.nDims);

% The declared angular counts govern the actual representation.
config.nu=options.macroModes;config.nv=options.microOrdinates;

% Checkpoint information
config.ckptDir = mdemat.utils.environment.outputDirectory('radiation_radiationConvergenceStudy', options.outputDirectory);
config.ckptDir = fullfile(config.ckptDir,char(options.meshType),sprintf('seed%d',options.meshSeed));

config.verbose=options.verbosity;
config.tFinal=options.finalTime;
config.cfl=options.cfl;
config.dt=options.dt;
config.useFilter=options.useFilter;
config.usePositivityLimiter=options.usePositivityLimiter;


% Parameter sweep
epsilon = study.Epsilon;
order = study.Orders;
for k = 1:length(epsilon)
    config.epsilon = epsilon(k);
    config.ckptPostfix = sprintf('epsilon%.0e', epsilon(k));

    for j = 1:length(order)
        switch order(j)
            case 1
                config.tOdeIntName = 'be';
                config.xBasisOrder = 1;
            case 2
                config.tOdeIntName = 'sdirk2';
                config.xBasisOrder = 2;
            case 3
                config.tOdeIntName = 'sdirk3';
                config.xBasisOrder = 3;
        end
        if options.integrator~="auto",config.tOdeIntName=char(options.integrator);end
        config.ckptPrefix = [upper(config.schemeName), num2str(config.xBasisOrder)];
        switch config.id
            case 'ex01_1dt_ft'
                config.ckptPrefix = strjoin({'FT1DT', config.ckptPrefix}, '_');
            case 'ex01_1ds_ft'
                config.ckptPrefix = strjoin({'FT1DS', config.ckptPrefix}, '_');
            case 'ex01_2dt_ft'
                config.ckptPrefix = strjoin({'FT2DT', config.ckptPrefix}, '_');
            case 'ex01_2ds_ft'
                config.ckptPrefix = strjoin({'FT2DS', config.ckptPrefix}, '_');
            case 'ex01_3d_ft'
                config.ckptPrefix = strjoin({'FT3D', config.ckptPrefix}, '_');
            case 'ex01_1dt_ds'
                config.ckptPrefix = strjoin({'DS1DT', config.ckptPrefix}, '_');
            case 'ex01_1ds_ds'
                config.ckptPrefix = strjoin({'DS1DS', config.ckptPrefix}, '_');
            case 'ex01_2dt_ds'
                config.ckptPrefix = strjoin({'DS2DT', config.ckptPrefix}, '_');
        end
        config.ckptTimeStamps = [];
        fileName = sprintf('%s_state_%s.mat', config.ckptPrefix, config.ckptPostfix);
        fileName = fullfile(config.ckptDir, fileName);

        [config, ~, state, result] = run(config, options);

        cases{end+1} = radiationCase(config,state,result);
        if options.write
            mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config,options), ...
                createDirectory=true, overwrite=options.overwrite);
        end

    end
end

%% SIMULATION


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

result = radiationResult("radiationConvergenceStudy",options,state,result,cases);

end

function [config, scheme, state, result] = run(config, options)
plotSchedule=mdemat.application.experiment.observationPlan(options);

config.ckptOverwrite=options.overwrite;
if ~options.write,config.ckptTimeStamps=[];end
if config.nDims>=3||(config.nDims==2&&strcmp(config.vDimReduction,'symmetry'))
    if isscalar(config.nv),config.nv=repmat(config.nv,1,2);end
    assert(numel(config.nv)==2,'mdemat:example:AngularCounts','Spherical microscopic quadrature requires two per-axis counts.');
else
    assert(isscalar(config.nv),'mdemat:example:AngularCounts','This angular geometry requires one microscopic count.');
end


% Physical parameters
config.omega = repmat(pi / config.L, 1, config.nDims); % Wave number
if contains(config.id, 'ft')
    config.decomposition=options.decomposition;
    config.ic = fInitFs(config);
    config.bc = [];
    config.exact = fExactFs(config);
    config.scattering = [];
    config.absorption = [];
    config.source = [];
else
    config.lambda = options.decayRate;
    config.decomposition=options.decomposition;
    config.timeScale=options.timeScale;
    config.scatteringScale=options.scatteringScale;
    config.absorptionScale=options.absorptionScale;
    config.ic = fInitDs(config);
    config.bc = [];
    % config.exact = [];
    % config.scattering = scatteringDs(config);
    % config.absorption = [];
    % config.source = [];
    config.exact = fExactDs(config);
    config.scattering = scatteringDs(config);
    config.absorption = absorptionDs(config);
    config.source = sourceDs(config);
end


% Construct and configure scheme
switch config.schemeName
    case 'mmdg'
        schemeConfig=radiationCheckpointConfig(config,options);
        scheme = mdemat.application.radiation.MmDgScheme(config=schemeConfig);
end

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
plotOptions.Times = linspace(0, scheme.getConfig('tFinal'), 1+1);
if ~isempty(plotSchedule.RequestedTimes),plotOptions.Times=plotSchedule.RequestedTimes;end
plotOptions.MaxFrameRate=options.frameRate;
plotOptions.Components = struct('U', [], 'G', [], 'F', 1);
plotOptions.DatasetTypes.('REF') = 'exact';
plotOptions.DatasetTypes.(scheme.getConfig('sId')) = 'numeric';
switch config.nDims
    case 1
        if options.plot, plotOptions.Modes{end+1} = '1d'; end
    case 2
        % plotOptions.Modes{end+1} = '2d';
        if options.plot, plotOptions.Modes{end+1} = 'slice1d'; end
    case 3
        if options.plot, plotOptions.Modes{end+1} = 'slice1d'; end
end

% Configure analyzer
analysisOptions = scheme.Observation.Analysis;
analysisOptions.NLevels = options.levels;
analysisOptions.PointsPerDimension = 4;
M = scheme.getConfig('M');
N = scheme.getConfig('N');
analysisOptions.Components = struct('U', 1:M, 'G', 1:N, 'F', []);
analysisOptions.Reductions.U.v = 'sequence';
analysisOptions.Reductions.G.v = 'sequence';
analysisOptions.Reductions.F.v = 'sequence';
scheme.setObservation('plot', plotOptions);
scheme.setObservation('analysis', analysisOptions);


% Build velocity discretization (SumSpace)
if config.nu > 0
    vMacroElement = mdemat.common.spm.angularSpace(config.nDims, ...
        config.nu, reduction=config.vDimReduction, np=config.nv);
    vMacroDisc = vMacroElement;
else
    vMacroDisc = [];
end

if all(config.nv > 0)
    if config.nDims == 2 && strcmp(config.vDimReduction, 'symmetry')
        nVDims = 3;
    else
        nVDims = config.nDims;
    end
    vMicroElement = mdemat.custom.kinetic.angularSamples(nVDims, ...
        config.nv, reduction=config.vDimReduction);
    vMicroDisc = vMicroElement;
else
    vMicroDisc = [];
end

vDisc = mdemat.custom.kinetic.WeightedSumSpace(vMacroDisc, vMicroDisc);

% Build spatial discretization
xDisc = mdemat.application.discretizeBox(config, ...
    meshType=options.meshType, seed=options.meshSeed);

% Create state and run simulation
state = mdemat.application.radiation.MacroMicroState(xDisc, vDisc);
[state, tables, studyReport] = scheme.converge(state);
result = struct('Tables',tables,'RunReport',studyReport,'completed',true, ...
    'diagnostics',state.History);
preview=mdemat.common.execution.exampleResult("radiation","reference",""+options.meshType, ...
    state=state,solution=state.Dofs,details=struct('DisplayResolution',plotOptions.PointsPerDimension));
referenceSource=scheme.displayReferenceSource();
preview=mdemat.application.experiment.captureReferenceResult(preview,source=referenceSource);
if isfield(preview.Details,'References'),result.References=preview.Details.References;end

end

%% HELPER FUNCTIONS - FREE STREAMING

function h = fInitFs(config)
h = @(x, v) fInitFsImpl(x, v, config);
end

function f = fInitFsImpl(x, ~, config)
E = config.E;
omega = config.omega;
z = omega(:).' * x;
f = (1 + 0.05 * cos(z)) .* E;
end

function h = fExactFs(config)
h = @(x, v, t) fExactFsImpl(x, v, t, config);
end

function f = fExactFsImpl(x, v, t, config)
E = config.E;
omega = config.omega;
z = omega(:).' * (x - v .* t);
f = (1 + 0.05 * cos(z)) .* E;
end

%% HELPER FUNCTIONS - DIFFUSIVE SCALING

function h = fInitDs(config)
h = @(x, v) fInitDsImpl(x, v, config);
end

function f = fInitDsImpl(x, v, config)
E = config.E;
omega = config.omega;
epsilon = config.epsilon;
sigma_s = scatteringDsImpl(x, config);
z = omega(:).' * x;
y = omega(:).' * v;
f = (sin(z) - epsilon * y .* cos(z) ./ sigma_s) .* E;
end

function h = fExactDs(config)
h = @(x, v, t) fExactDsImpl(x, v, t, config);
end

function f = fExactDsImpl(x, v, t, config)
E = config.E;
omega = config.omega;
lambda = config.lambda;
epsilon = config.epsilon;
sigma_s = scatteringDsImpl(x, config);
z = omega(:).' * x;
y = omega(:).' * v;
f = exp(-lambda*t) * (sin(z) - epsilon * y .* cos(z) ./ sigma_s) .* E;
end

function h = scatteringDs(config)
h = @(x) scatteringDsImpl(x, config);
end

function C = scatteringDsImpl(x, ~)
C = ones(1, size(x, 2));
end

function h = absorptionDs(config)
h = @(x) absorptionDsImpl(x, config);
end

function C = absorptionDsImpl(x, ~)
C = zeros(1, size(x, 2));
end

function h = sourceDs(config)
h = @(x, v, t) sourceDsImpl(x, v, t, config);
end

function S = sourceDsImpl(x, v, t, config)
E = config.E;
omega = config.omega;
lambda = config.lambda;
epsilon = config.epsilon;
alpha = config.timeScale;
beta = config.scatteringScale;
gamma = config.absorptionScale;
z = omega(:).' * x;
y = omega(:).' * v;
ea = epsilon^alpha;
eb = epsilon^beta;
eg = epsilon^gamma;
sigma_s = scatteringDsImpl(x, config);
sigma_a = absorptionDsImpl(x, config);

% \partial_t f
T1 = -lambda * exp(-lambda*t) * (sin(z) - epsilon * y .* cos(z) ./ sigma_s) .* E;
% v \cdot \nabla_x f
T2 = exp(-lambda*t) * y .* (cos(z) + epsilon * y .* sin(z) ./ sigma_s) .* E;
% -\sigma_s * g
T3 = -epsilon * exp(-lambda*t) * y .* cos(z) .* E;
% \sigma_a * f
T4 = exp(-lambda*t) * sigma_a .* (sin(z) - epsilon * y .* cos(z) ./ sigma_s) .* E;

S = (ea * T1 + T2 + eb * T3 + eg * T4) ./ eg;
end

function identity = studyIdentity(config,options)
% Scalar model values and callback slots are compared; callback code is bound
% explicitly by this named study and is never serialized or certified.
identity = struct('Study',mfilename,'DefinitionRevision',3, ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
    'Configuration',mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=setdiff(fieldnames(config),{'timer','visualizer','analyzer','verbose','paths','components','exact','errorTypes','eId','titlePrefix','title','plotOptions','linearAssemblyMaxBytes'},'stable')));
end

function counts=axisCounts(value,dimension)
if isscalar(value),counts=repmat(value,1,dimension);else,counts=reshape(value,1,[]);end
assert(numel(counts)==dimension,'mdemat:example:Resolution','Supply one resolution per physical coordinate.');
end
