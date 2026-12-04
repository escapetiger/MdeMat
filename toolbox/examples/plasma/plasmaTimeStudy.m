function output = plasmaTimeStudy(options)
%   Execute the declared numerical study with the resolved named options.
arguments
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.plot (1,1) logical
    options.outputDirectory (1,1) string
    options.overwrite (1,1) logical
    options.checkpointPrefix (1,1) string
    options.checkpointPostfix (1,1) string
    options.checkpointFigureName (1,1) string
    options.modelVariant (1,1) string {mustBeMember(options.modelVariant,["ex01ldh","ex01ldi"])}
    options.configFile (1,1) string
    options.degree (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.basisType (1,1) string {mustBeMember(options.basisType,"nodal")}
    options.basisPattern (1,1) string {mustBeMember(options.basisPattern,["P","Q"])}
    options.integrators (1,:) string
    options.splitting (1,1) string {mustBeMember(options.splitting,["","lie_trotter","strang"])}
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
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
    options.modes (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(options.modes,2),mustBeFinite}
    options.tau0 (1,1) double {mustBeReal,mustBePositive,mustBeNonempty}
    options.epsilon (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.dtList (1,:) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% Keep the model/study configuration contract local to this research case.
options = plasmaOptions(options,optionInfo);
options.beforeFigures = [];
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
state = [];
% Run the retained research study; return its final workspace state and assessment.
%==========================================================================
% FileName: plasmaTimeStudy.m
% Description:
%   Temporal convergence test for the ex01ldh AP-DG-Hermite Vlasov problem.
%
%   The spatial mesh and Hermite truncation are fixed. Only dt is refined.
%   Temporal errors are estimated from consecutive solutions with dt and
%   dt/2, using the same final time and the same discrete spatial space.
%==========================================================================


%% PROBLEM CONFIGURATION
config0 = plasmaConfig(options);
config0.schemeName = 'apdghs'; % This study explicitly constructs ApDghsScheme.

% Match ex01ldh in plasmaConvergenceStudy.m.
config0.id = char(options.modelVariant);
config0.nDims = 1;
config0.L = options.domainLength;
config0.xBBox = [0, config0.L];
if options.modelVariant=="ex01ldi",config0.xBBox=[-config0.L,config0.L];end
config0.kappa = plasmaWaveNumber(config0,options);
config0.T0 = options.temperature;
config0.delta = options.amplitude;
config0.nx = options.resolution;
config0.nh = options.modes;
config0.epsilon = options.epsilon(1);
config0.tau0 = options.tau0(1);
config0.tau = config0.tau0 * config0.epsilon;
config0.tFinal = options.finalTime;
config0.vBBox = options.velocityBounds;
config0.ckptTimeStamps = options.checkpointTimes;
config0.bc = [];
config0.exact = [];
config0.verbose = options.verbosity;

% Disable CFL explicitly: only the fixed time step below controls dt.
config0.cfl = [];

% Each dt divides T=1 exactly. The last entry is an additional finer run
% needed to estimate the order for the smallest dt in dtList.
dtList = options.dtList;
study=struct('DtList',options.dtList);
dtList = study.DtList;
assert(isvector(dtList) && ~isempty(dtList) && all(isfinite(dtList) & dtList>0), ...
    'mdemat:examples:TimeSteps','DtList must contain positive finite time steps.');
assert(all(abs(dtList(1:end-1)./dtList(2:end)-2)<32*eps), ...
    'mdemat:examples:TimeRatios','The consecutive-difference order estimator requires halved DtList entries.');
dtAll = [dtList, dtList(end)/2];

% Build the same equilibrium and initial data as plasmaConvergenceStudy.m.
if ~isfield(config0,'dt'), config0.dt = []; end
config0.ckptOverwrite=options.overwrite;
if ~options.write,config0.ckptTimeStamps=[];end
config0.tau = config0.tau0*config0.epsilon;
config0.phiInf = phiInf(config0);
config0.EInf = EInf(config0);
config0.cInf = cInf(config0);
config0.rhoInf = rhoInf(config0);
config0.rhoi = @(x) ionDensityImpl(config0, x); % -phiInf''=rhoInf-rhoi.
config0.sqrtRhoInf = sqrtRhoInf(config0);
config0.dSqrtRhoInf = dSqrtRhoInf(config0);
config0.ic = DInit(config0);



%% RUN WITH SUCCESSIVELY REFINED TIME STEPS
states = cell(numel(dtAll), 1);
runReports = cell(numel(dtAll), 1);

for j = 1:numel(dtAll)
    cfg = config0;
    cfg.dt = dtAll(j);
    cfg.cfl = [];

    fprintf('\n[M] Time-convergence run %d/%d: dt = %.8g\n', ...
        j, numel(dtAll), dtAll(j));

    [scheme, state] = buildProblem(cfg, options);
    % Observe the last requested dt, never the extra dt/2 comparison run.
    if options.plot&&j==numel(dtList),plasmaObservation(scheme,options);end
    [states{j}, runReports{j}] = scheme.run(state);

    % Check that each run reached the same final time.
    tReached = scheme.TDisc.Time.Now;
    tolT = 100*eps(max(1, cfg.tFinal));
    assert(abs(tReached - cfg.tFinal) <= tolT, ...
        'Time integration did not reach the prescribed final time.');
end

%% ESTIMATE TEMPORAL ERRORS AND ORDERS
% E(dt) = || U_dt - U_(dt/2) ||.
% If the method is in its asymptotic temporal regime, E(dt) = O(dt^q),
% and E(dt)/E(dt/2) should approach 2^q.
nDt = numel(dtList);
errD = zeros(nDt, 1);
errPsi = zeros(nDt, 1);
errQ = zeros(nDt, 1);

for j = 1:nDt
    errD(j) = spatialL2SequenceError(states{j}, states{j+1}, 'D');
    errPsi(j) = spatialL2SequenceError(states{j}, states{j+1}, 'Psi');
    errQ(j) = spatialL2SequenceError(states{j}, states{j+1}, 'Q');
end

orderD = nan(nDt, 1);
orderPsi = nan(nDt, 1);
orderQ = nan(nDt, 1);

for j = 1:nDt-1
    orderD(j) = observedOrder(errD(j), errD(j+1));
    orderPsi(j) = observedOrder(errPsi(j), errPsi(j+1));
    orderQ(j) = observedOrder(errQ(j), errQ(j+1));
end

result = table(dtList(:), errD, orderD, errPsi, orderPsi, errQ, orderQ, ...
    'VariableNames', {'dt', 'D_L2_sequence_Error', 'D_Order', ...
    'Psi_L2_Error', 'Psi_Order', 'Q_L2_Error', 'Q_Order'});

disp(result);

result.Properties.UserData = struct('Study', 'plasma/plasmaTimeStudy', ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
    'Comparison', 'interlevel', 'Reference', 'same-space accepted solution at dt/2', ...
    'SpatialNorm', 'L2', 'DComponentNorm', 'sequence', 'FinalTime', config0.tFinal, ...
    'Epsilon',config0.epsilon,'Tau0',config0.tau0, ...
    'Fields', {{'D', 'Psi', 'Q'}}, 'DComponentIds', {1:config0.nh}, ...
    'PsiComponentIds', 1, 'QComponentIds', 1, 'Density', 8, ...
    'TimeSteps', dtAll, 'OrderColumns', {{'D_Order', 'Psi_Order', 'Q_Order'}}, ...
    'Defined', ~isnan([orderD, orderPsi, orderQ]), ...
    'Finite', isfinite([orderD, orderPsi, orderQ]));
report = struct('Levels', {runReports}, 'TimeSteps', dtAll);
if options.write
    directory = mdemat.utils.environment.outputDirectory('plasma_plasmaTimeStudy', ...
        options.outputDirectory);
    mdemat.custom.execution.writeStudyTables(directory, result, report=report, ...
        metadata=result.Properties.UserData, overwrite=options.overwrite);
    fprintf('\n[M] Results written to %s\n', directory);
end

%% LOCAL FUNCTIONS


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

output = plasmaStudyResult("plasmaTimeStudy",options,state,result,report);

end

function [scheme, state] = buildProblem(config, options)
    config.ckptOverwrite=options.overwrite;
    if ~options.write,config.ckptTimeStamps=[];end
    schemeConfig=plasmaCheckpointConfig(config,options);
    scheme = mdemat.application.plasma.ApDghsScheme(config=schemeConfig);

    vElement = mdemat.common.spm.hermiteSpace( ...
        1, config.nh, temperature=config.T0);
    vDisc = vElement;

    xDisc = plasmaSpatialSpace(config,options);
    state = mdemat.application.plasma.ApHermiteState(xDisc, vDisc);
end

function e = spatialL2SequenceError(state, ref, fieldName)
    % Compute spatial L2 error for each column, then aggregate columns in l2.
    % State and reference must use the same spatial and Hermite spaces.
    space = state.XDisc;
    C = state.Dofs.(fieldName);
    CRef = ref.Dofs.(fieldName);

    assert(size(C, 1) == size(CRef, 1) && ...
        size(C, 2) == size(CRef, 2), ...
        'State and reference dimensions differ for field %s.', fieldName);

    plan = mdemat.common.fem.samplingPlan(space,ceil(nthroot(8,space.NDims)));
    xRef = plan.Nodes;

    U = space.eval(xRef, C);
    URef = space.eval(xRef, CRef);
    R = mdemat.utils.analyze.weightedError(U.',URef.',plan.Weights);

    % R contains one spatial L2 error for each component/Hermite mode.
    e = norm(R.ComponentL2,2);
end

function q = observedOrder(e1, e2)
    if e1 > 0 && e2 > 0 && isfinite(e1) && isfinite(e2)
        q = (log(e1)-log(e2))/log(2);
    else
        q = NaN;
    end
end

function h = DInit(config)
    h = @(x, varargin) DInitImpl(config, x, varargin{:});
end

function D = DInitImpl(config, x, varargin)
    if isempty(varargin)
        nh = config.nh;
    else
        nh = varargin{1};
    end

    rhoInf = rhoInfImpl(config, x);
    D0 = (rhoInf + config.delta*cos(config.kappa*x)) ./ sqrt(rhoInf);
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
            phi = 0.2*sin(config.kappa*x);
        otherwise
            error('Unknown test id: %s', config.id);
    end
end

function h = rhoInf(config)
    h = @(x) rhoInfImpl(config, x);
end

function rho = rhoInfImpl(config, x)
    rho = config.cInf * exp(-phiInfImpl(config, x)/config.T0);
end

function h = sqrtRhoInf(config)
    h = @(x) sqrt(rhoInfImpl(config, x));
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
    % Preserve the normalization convention in the original example.
    c = 2*config.L / integral( ...
        @(x) exp(-phiInfImpl(config, x)/config.T0), -config.L, config.L);
end
