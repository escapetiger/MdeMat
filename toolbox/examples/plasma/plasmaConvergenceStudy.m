function output = plasmaConvergenceStudy(options)
%   Execute the declared numerical study with the resolved named options.
% Run the retained research study; return its final workspace state and assessment.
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
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.basisType (1,1) string {mustBeMember(options.basisType,"nodal")}
    options.basisPattern (1,1) string {mustBeMember(options.basisPattern,["P","Q"])}
    options.integrators (1,:) string
    options.splitting (1,1) string {mustBeMember(options.splitting,["","lie_trotter","strang"])}
    options.cfl double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.dt double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.verbosity (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.checkpointTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.frameRate (1,1) double {mustBeReal,mustBePositive}
    options.domainLength (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.waveNumber double {mustBeScalarOrEmpty,mustBeReal,mustBeFinite,mustBePositive}
    options.temperature (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.amplitude (1,1) double {mustBeReal,mustBeFinite}
    options.velocityBounds (1,2) double {mustBeReal,mustBeFinite}
    options.useSemiImplicit (1,1) logical
    options.useFilter (1,1) logical
    options.dealiasingType (1,1) string {mustBeMember(options.dealiasingType,["hou-li","tc","quasi-tc"])}
    options.dealiasingBeta (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dealiasingGamma (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.dealiasingCutoff (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeLessThanOrEqual(options.dealiasingCutoff,1)}
    options.operatorA (2,2) cell
    options.operatorB (2,2) cell
    options.modes (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.modes,2),mustBeFinite}
    options.modelVariant (1,1) string {mustBeMember(options.modelVariant,["ex01ldh","ex01ldi"])}
    options.epsilon (1,:) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.levels (1,1) double {mustBeInteger,mustBePositive,mustBeFinite}
    options.tau0 (1,:) double {mustBeReal,mustBePositive,mustBeNonempty}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% Keep the model/study configuration contract local to this research case.
options = plasmaOptions(options,optionInfo);
options.beforeFigures = [];
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
study=struct('Epsilon',options.epsilon,'NLevels',options.levels,'Tau0',options.tau0);
options.levels = study.NLevels;
assert(isscalar(study.NLevels) && isfinite(study.NLevels) && study.NLevels>=1 && study.NLevels==fix(study.NLevels), ...
    'mdemat:examples:StudyLevels','NLevels must be a positive integer.');
state = []; result = [];

%==========================================================================
% FileName: plasmaConvergenceStudy
% Author: Yi CAI
% Date: 13/09/2025
% Description:
%   Convergence test.
%==========================================================================


%% EXECUTION
% Common configuration file
config = plasmaConfig(options);
config.schemeName = 'apdghs'; % This study explicitly constructs ApDghsScheme.

% Checkpoint information
config.id = char(options.modelVariant);
config.ckptDir = mdemat.utils.environment.outputDirectory('plasma_plasmaConvergenceStudy', options.outputDirectory);
config.ckptPrefix = [upper(config.schemeName), num2str(config.xBasisOrder)];
if config.useFilter
    config.ckptPrefix = ['F', config.ckptPrefix];
end
switch config.id
    case 'ex01ldh'
        config.ckptPrefix = strjoin({'LDH', config.ckptPrefix}, '_');
    case 'ex01ldi'
        config.ckptPrefix = strjoin({'LDI', config.ckptPrefix}, '_');
end
config.tFinal = options.finalTime;
config.vBBox = options.velocityBounds;
config.ckptTimeStamps = options.checkpointTimes;


% Test the convergence rate from short to long time scale
epsilon = study.Epsilon;
tau0 = study.Tau0;
scanData = cell(numel(epsilon),numel(tau0));
scanReports = cell(size(scanData));
for k1 = 1:length(epsilon)
    for k2 = 1:length(tau0)
        config.epsilon = epsilon(k1);
        config.tau0 = tau0(k2);
        % config.tFinal = epsilon(k1);
        config.ckptPostfix = sprintf('epsilon%.0e_tau0%.0e', epsilon(k1), tau0(k2));
        fileName = sprintf('%s_state_%s.mat', config.ckptPrefix, config.ckptPostfix);
        fileName = fullfile(config.ckptDir, fileName);

        [config, scheme, state, result, scanReports{k1,k2}] = run(config, options);
        scanData{k1,k2} = result;
        if options.write
            mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config, options), ...
                createDirectory=true, overwrite=options.overwrite);
        end

    end
end

result = scanData;
execution = struct('Levels',{scanReports},'Epsilon',epsilon,'Tau0',tau0);
%% SIMULATION


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

output = plasmaStudyResult("plasmaConvergenceStudy",options,state,result,execution);

end

function [config, scheme, state, result, studyReport] = run(config, options)
plotSchedule=mdemat.application.experiment.observationPlan(options);

config.nDims = 1; % Dimension
switch config.id
    case 'ex01ldh'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [0, config.L]; % Spatial bounding box
    case 'ex01ldi'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [-config.L, config.L]; % Spatial bounding box
end
config.T0 = options.temperature; % Temperature parameter
config.delta = options.amplitude; % Perturbation
config.nx = options.resolution; % Grid resolution
config.nh = options.modes; % Number of Hermite modes - 1
config.verbose = options.verbosity;
if ~isfield(config,'dt'), config.dt = []; end
config.ckptOverwrite=options.overwrite;
if ~options.write,config.ckptTimeStamps=[];end
config.tau = config.tau0 * config.epsilon;
config.phiInf = phiInf(config); % Electric potential equilibrium
config.EInf = EInf(config); % Electric field equilibrium
config.cInf = cInf(config); % Normalization constant
config.rhoInf = rhoInf(config); % Density equilibrium
config.rhoi = @(x) ionDensityImpl(config, x); % -phiInf''=rhoInf-rhoi.
config.sqrtRhoInf = sqrtRhoInf(config); % Square root of density equilibrium
config.dSqrtRhoInf = dSqrtRhoInf(config); % Derivative of square root of density equilibrium
config.ic = DInit(config); % Initial hermite coefficients
config.bc = []; % Boundary condition
config.exact = []; % Exact solution


% Construct and configure scheme
schemeConfig=plasmaCheckpointConfig(config,options);
scheme = mdemat.application.plasma.ApDghsScheme(config = schemeConfig);

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
plotOptions.Times = linspace(0, scheme.getConfig('tFinal'), 1+1);
if ~isempty(plotSchedule.RequestedTimes),plotOptions.Times=plotSchedule.RequestedTimes;end
plotOptions.MaxFrameRate=options.frameRate;
plotOptions.Components = struct('D', [], 'Psi', [], 'Q', [], 'F', 1);
plotOptions.DatasetTypes.(scheme.getConfig('sId')) = 'numeric';
if options.plot, plotOptions.Modes{end+1} = '2d'; end

% Configure analyzer
analysisOptions = scheme.Observation.Analysis;
analysisOptions.NLevels = options.levels;
analysisOptions.PointsPerDimension = 4;
analysisOptions.Components = struct('D', 'all', 'Psi', 1, 'Q', 1);
analysisOptions.Reductions.D.v = 'sequence';
scheme.setObservation('plot', plotOptions);
scheme.setObservation('analysis', analysisOptions);


vElement = mdemat.common.spm.hermiteSpace(1, config.nh, temperature= config.T0);
vDisc = vElement;

xDisc = plasmaSpatialSpace(config,options);
state = mdemat.application.plasma.ApHermiteState(xDisc, vDisc);
[state, result, studyReport] = scheme.converge(state);
if options.write
    prefix = string(config.ckptPrefix)+"_"+string(config.ckptPostfix);
    mdemat.custom.execution.writeStudyTables(config.ckptDir, result, prefix=prefix, ...
        report=studyReport, metadata=struct('Study', mfilename,'MeshType',options.meshType,'MeshSeed',options.meshSeed,'Epsilon',config.epsilon,'Tau0',config.tau0), overwrite=options.overwrite);
end
end

%% HELPER FUNCTIONS

function h = DInit(config)
h = @(x, varargin) DInitImpl(config, x, varargin{:});
end

function D = DInitImpl(config, x, varargin)
if isempty(varargin), nh = config.nh; else, nh = varargin{1}; end
kappa = config.kappa;
delta = config.delta;
rhoInf = rhoInfImpl(config, x);
D0 = (rhoInf + delta * cos(kappa*x)) ./ sqrt(rhoInf);
D = [D0; zeros(nh-1, size(x, 2))];
end

function h = phiInf(config)
h = @(x) phiInfImpl(config, x);
end

function phi = phiInfImpl(config, x)
switch config.id
    case 'ex01ldh'
        phi = zeros(1, size(x, 2));
    case 'ex01ldi'
        kappa = config.kappa;
        phi = 0.2*sin(kappa*x);
end
end

function h = rhoInf(config)
h = @(x) rhoInfImpl(config, x);
end

function rho = rhoInfImpl(config, x)
cInf = config.cInf;
T0 = config.T0;
rho = cInf * exp(-phiInfImpl(config, x) / T0);
end

function h = sqrtRhoInf(config)
h = @(x) sqrtRhoInfImpl(config, x);
end

function rho = sqrtRhoInfImpl(config, x)
rho = sqrt(rhoInfImpl(config, x));
end

function h = EInf(config)
% E_inf=-phi_inf' is analytic; numeric examples require no symbolic license.
h = @(x) -potentialDerivative(config, x);
end


function h = dSqrtRhoInf(config)
% (sqrt(rho_inf))'=-phi_inf'*sqrt(rho_inf)/(2*T0).
h = @(x) -potentialDerivative(config, x).*sqrt(rhoInfImpl(config, x))/(2*config.T0);
end

function value = ionDensityImpl(config, x)
% The prescribed Boltzmann equilibrium also solves its background Poisson
% equation: -phi_inf''=rho_inf-rho_i, hence rho_i=rho_inf+phi_inf''.
switch config.id
    case {'ex01ldh','ex02h','ex03ldh','ex03tsh'}
        curvature = zeros(1,size(x,2));
    case {'ex01ldi','ex02i','ex03ldi'}
        curvature = -0.2*config.kappa^2*sin(config.kappa*x);
    case 'ex03tsi'
        curvature = 0.1*config.kappa^2*cos(config.kappa*x);
    otherwise
        error('mdemat:plasma:UnknownEquilibrium','Unknown equilibrium: %s.',config.id);
end
value = rhoInfImpl(config,x)+curvature;
end

function value = potentialDerivative(config, x)
switch config.id
    case {'ex01ldh','ex02h','ex03ldh','ex03tsh'}
        value = zeros(1,size(x,2));
    case {'ex01ldi','ex02i','ex03ldi'}
        value = 0.2*config.kappa*cos(config.kappa*x);
    case 'ex03tsi'
        value = 0.1*config.kappa*sin(config.kappa*x);
    otherwise
        error('mdemat:plasma:UnknownEquilibrium','Unknown equilibrium: %s.',config.id);
end
end


function c = cInf(config)
L = config.L;
T0 = config.T0;
phiInf = config.phiInf;
c = 2 * L / integral(@(x) exp(-phiInf(x)/T0), -L, L);
end

function identity = studyIdentity(config, options)
% Scalar model values and callback slots are compared; callback code is bound
% explicitly by this named study and is never serialized or certified.
identity = struct('Study',mfilename,'DefinitionRevision',4, ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
    'Configuration',mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=setdiff(fieldnames(config),{'timer','visualizer','analyzer','verbose','paths','components','exact','errorTypes','eId','titlePrefix','title','plotOptions','linearAssemblyMaxBytes'},'stable')));
end
