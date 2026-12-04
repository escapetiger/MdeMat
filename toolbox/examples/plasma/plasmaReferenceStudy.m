function output = plasmaReferenceStudy(options)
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
    options.epsilon (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.tau0 (1,:) double {mustBeReal,mustBePositive,mustBeNonempty}
    options.referenceNx (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.referenceModes (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.referenceCheck (1,1) logical
    options.expectedOrder (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.studies struct
    options.splitMode (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.density (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.reuseReference (1,1) logical
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% Keep the model/study configuration contract local to this research case.
options = plasmaOptions(options,optionInfo);
options.beforeFigures = [];
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
result = {};
%==========================================================================
% FileName: plasmaReferenceStudy.m
% Description:
%   Convergence against a single fine reference solution for the ex01ldh
%   Landau damping test.
%
%   1. Compute (or load) a reference solution with nx = refNx and
%      refModes Hermite modes.
%   2. Compute coarser solutions and measure
%          || f_(h,N) - f_ref ||_{L2}  (all Hermite modes, coarse
%                                       zero-padded),
%      split into modes k < kSplit and k >= kSplit, plus the errors on
%      Q (electric field) and Psi (potential).
%
%   Two studies are run for each tau0:
%     'space' : nModes fixed (even), h refined         -> spatial order
%     'joint' : nModes = nx (same label as the MATLAB runs) -> joint
%
%   Mesh convention (as everywhere in this module):
%       nx labels twice the physical interval-cell count for both mesh types.
%   With the default refNx = 512, refModes = 512 the reference has 256
%   cells and 512 modes, i.e. the "512 x 512" level of plasmaConvergenceStudy.
%
%   Comparison across meshes uses positive Gaussian quadrature on the union
%   of both physical vertex sets. Both reconstructions use their actual
%   reference cell and containing physical cell; nested meshes are not assumed.
%   The 'joint' study couples x resolution with Hermite truncation, not time.
%
%   Reference quality: the reference itself carries a spatial error.
%   With refCheck = true it is estimated as
%       |f_ref - f_(refNx/2, refModes)| / (2^p - 1),  p = 2 (P1),
%   and rows whose error is within 10x this estimate are flagged.
%   Rule of thumb: keep the finest tested mesh at least 4x coarser than
%   the reference.
%==========================================================================


%% RESOLVED EXPERIMENT PARAMETERS
parameters=struct('Tau0',options.tau0,'ReferenceNx',options.referenceNx,'ReferenceModes',options.referenceModes, ...
    'ReferenceCheck',options.referenceCheck,'ExpectedOrder',options.expectedOrder,'Studies',options.studies, ...
    'SplitMode',options.splitMode,'Density',options.density,'ReuseReference',options.reuseReference);
tFinal=options.finalTime;dt=options.dt;delta=options.amplitude;
tau0List=parameters.Tau0; refNx=parameters.ReferenceNx; refModes=parameters.ReferenceModes;
refCheck=parameters.ReferenceCheck; expectedP=parameters.ExpectedOrder; study=parameters.Studies;
kSplit=parameters.SplitMode; density=parameters.Density; reuseRef=parameters.ReuseReference;
outDir = mdemat.utils.environment.outputDirectory('plasma_plasmaReferenceStudy', ...
    options.outputDirectory);
if options.modelVariant~="ex01ldh",outDir=fullfile(outDir,char(options.modelVariant));end

validateattributes(refNx,{'numeric'},{'scalar','positive','integer','finite'});
validateattributes(refModes,{'numeric'},{'scalar','>=',2,'integer','finite'});
assert(mod(refNx,2)==0&&(~refCheck||mod(refNx,4)==0), ...
    'mdemat:examples:ReferenceResolution','Use an even reference label; referenceCheck also requires an even half-resolution label.');
validateattributes(density,{'numeric'},{'scalar','positive','finite'});
assert(isstruct(study) && ~isempty(study) && isequal(sort(fieldnames(study)),sort({'name';'nx';'nModes'})), ...
    'mdemat:examples:ReferenceStudies','Each reference study requires name, nx and nModes.');
assert(all(arrayfun(@(item)(ischar(item.name)||isstring(item.name))&&isscalar(string(item.name))&&strlength(string(item.name))>0,study)), ...
    'mdemat:examples:ReferenceStudies','Each study name must be one nonempty text value.');
for s = 1:numel(study)
    validateattributes(study(s).nx,{'numeric'},{'vector','nonempty','positive','integer','finite'});
    validateattributes(study(s).nModes,{'numeric'},{'vector','nonempty','>=',2,'integer','finite'});
    assert(numel(study(s).nx)==numel(study(s).nModes) && all(mod(study(s).nx,2)==0), ...
        'mdemat:examples:ReferenceStudies','Use one mode count per even nx label.');
    assert(all(study(s).nx<=refNx), 'mdemat:examples:ReferenceResolution', ...
        'The reference resolution must not be coarser than any tested space.');
    assert(all(study(s).nModes <= refModes), ...
        'Tested nModes must not exceed refModes.');
    assert(isvector(study(s).nx) && all(diff(study(s).nx)>0), ...
        'mdemat:examples:MeshLevels','Study nx entries must be strictly increasing.');
end

%% COMMON CONFIGURATION (same validated equilibrium family as plasmaConvergenceStudy)
config0 = plasmaConfig(options);
config0.schemeName = 'apdghs'; % This study explicitly constructs ApDghsScheme.

config0.id = char(options.modelVariant);
config0.nDims = 1;
% Reference/study
% solves retain their separately declared refNx and study(s).nx labels.
config0.nx = study(1).nx(1);
config0.L = options.domainLength;
config0.xBBox = [0, config0.L];
if options.modelVariant=="ex01ldi",config0.xBBox=[-config0.L,config0.L];end
config0.kappa = plasmaWaveNumber(config0,options); % One integral Fourier wave: periodic and neutral.
config0.T0 = options.temperature;
config0.delta = options.amplitude;
config0.epsilon = options.epsilon(1);
config0.tFinal = options.finalTime;
config0.vBBox = options.velocityBounds;
config0.ckptTimeStamps = options.checkpointTimes;
config0.bc = [];
config0.exact = [];
config0.verbose = options.verbosity;
config0.cfl = options.cfl;
config0.dt = options.dt;

config0.tau0 = tau0List(1);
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
tFinal=config0.tFinal; dt=config0.dt;



result = cell(1,numel(tau0List)*numel(study));
resultIndex = 0;

fprintf('[M] xBasisOrder = %d (%s), T = %g, dt = %g\n', ...
    config0.xBasisOrder, config0.xBasisType, tFinal, dt);
fprintf('[M] Reference: nx = %d (%d cells), %d modes\n', ...
    refNx, refNx/2, refModes);

%% MAIN LOOP
for tauIndex=1:numel(tau0List)
    tau0=tau0List(tauIndex);
    cfgT = config0;
    cfgT.tau0 = tau0;
    cfgT.tau = cfgT.tau0 * cfgT.epsilon;
    fprintf('\n================ tau0 = %g ================\n', tau0);

    % ---- Reference -------------------------------------------------------
    refFile = fullfile(outDir, sprintf( ...
        'ref_tau0%.0e_nx%d_modes%d_P%d_T%g_dt%.0e.mat', ...
        tau0, refNx, refModes, config0.xBasisOrder-1, tFinal, dt));
    if options.write && reuseRef && isfile(refFile)
        fprintf('[M] Loading reference from %s\n', refFile);
        refConfig = cfgT;
        refConfig.nx = refNx;
        refConfig.nh = refModes;
        [refScheme, prototype] = buildProblem(refConfig, options);
        prototype = refScheme.initialize(prototype);
        [ref, provenance] = mdemat.custom.execution.loadStudyState(refFile, prototype, ...
            identity=studyIdentity(refConfig, options), expectedTime=refConfig.tFinal);
        refReport = struct('Status', 'LOADED', 'SourceFile', refFile, 'Reuse',provenance);
        referenceSource = 'loaded';
    else
        [ref, refReport] = runOne(cfgT, refNx, refModes, options);
        referenceSource = 'computed';
        if options.write
            refConfig=cfgT; refConfig.nx=refNx; refConfig.nh=refModes;
            mdemat.custom.execution.saveStudyState(refFile,ref,identity=studyIdentity(refConfig, options), ...
                createDirectory=true,overwrite=options.overwrite);
        end
    end

    caseOptions=options;
    [caseOptions.referencePreview,caseOptions.referencePreviewStatus]=mdematstudy.numericalReferenceSamples("plasma",ref,options.meshType, ...
        label="Accepted fine-grid numerical reference");
    refErr = NaN;
    checkReport = struct('Status', 'NOT_REQUESTED');
    if refCheck
        [refHalf, checkReport] = runOne(cfgT, refNx/2, refModes, options);
        e = crossMeshModeErrors(ref, refHalf, 'D', density);
        refErr = norm(e) / (2^expectedP - 1);
        fprintf('[M] Estimated reference error ~ %.3e\n', refErr);
    end

    % ---- Studies ---------------------------------------------------------
    for s = 1:numel(study)
        nxs = study(s).nx;
        nms = study(s).nModes;
        n = numel(nxs);
        eAll = zeros(n, 1); eLow = zeros(n, 1); eHigh = zeros(n, 1);
        eQ = zeros(n, 1); ePsi = zeros(n, 1);
        runReports = cell(1, n);
        for i = 1:n
            observePrimary=options.plot&&tauIndex==numel(tau0List)&&s==numel(study)&&i==n;
            [st, runReports{i}] = runOne(cfgT, nxs(i), nms(i), caseOptions,observePrimary);
            e = crossMeshModeErrors(ref, st, 'D', density);
            eAll(i) = norm(e);
            eLow(i) = norm(e(1:min(kSplit, end)));
            eHigh(i) = norm(e(kSplit+1:end));
            eQ(i) = norm(crossMeshModeErrors(ref, st, 'Q', density));
            ePsi(i) = norm(crossMeshModeErrors(ref, st, 'Psi', density));
        end

        nCells = nxs(:)/2;
        nearRef = eAll < 10*refErr;
        T = table(nxs(:), nCells, nms(:), eAll, orders(eAll, nxs), ...
            eLow, orders(eLow, nxs), eHigh, orders(eHigh, nxs), ...
            eQ, orders(eQ, nxs), ePsi, orders(ePsi, nxs), nearRef, ...
            'VariableNames', {'nx', 'nCells', 'nModes', 'D_all', 'O_all', ...
            sprintf('D_k_lt_%d', kSplit), 'O_low', ...
            sprintf('D_k_ge_%d', kSplit), 'O_high', ...
            'Q', 'O_Q', 'Psi', 'O_Psi', 'NearRefError'});
        fprintf('\n-- study ''%s'' (tau0 = %g) --\n', study(s).name, tau0);
        disp(T);
        if refCheck && any(nearRef)
            fprintf(['    Rows with NearRefError = true are within 10x the ', ...
                'estimated reference error;\n    their order is not ', ...
                'reliable. Use a finer reference or drop those rows.\n']);
        end
        T.Properties.UserData = struct('Study', 'plasma/plasmaReferenceStudy', ...
            'Comparison', 'supplied-fine-reference', 'ReferenceNx', refNx, ...
            'ReferenceModes', refModes, 'Density', density, 'Tau0', tau0,'Epsilon',cfgT.epsilon, ...
            'ModeSplit', kSplit, 'FinalTime', tFinal, 'ExpectedSpatialOrder', expectedP, ...
            'ReferenceSource', referenceSource, 'ReferenceFile', refFile, ...
            'ReferencePersisted', isfile(refFile), 'ReferenceTimeStep', cfgT.dt, ...
            'TimeStep', cfgT.dt, 'ReferenceCheckEnabled', refCheck, ...
            'ReferenceErrorEstimate', refErr, ...
            'ReferenceErrorEstimateDefinition', 'norm(reference minus half-resolution solution)/(2^expectedP-1)', ...
            'Reference', 'accepted fine solution; shared Hermite basis; absent modes zero-padded', ...
            'Fields', {{'D', 'Q', 'Psi'}}, 'SpatialNorm', 'L2', ...
            'ComponentReduction', 'Euclidean l2 of component spatial L2 norms', ...
            'HermiteIndexOrigin', 0, 'ComponentIdOrigin', 1, ...
            'ComponentIds', {1:refModes}, 'LowComponentIds', {1:min(kSplit, refModes)}, ...
            'HighComponentIds', {kSplit+1:refModes}, ...
            'OrderColumns', {{'O_all', 'O_low', 'O_high', 'O_Q', 'O_Psi'}});
        T.Properties.UserData.ErrorColumns = {'D_all',sprintf('D_k_lt_%d',kSplit),sprintf('D_k_ge_%d',kSplit),'Q','Psi'};
        T.Properties.UserData.PlotXAxis = 'nx';
        T.Properties.UserData.PlotScale = 'loglog';
        T.Properties.UserData.MeshType = options.meshType;
        T.Properties.UserData.MeshSeed = options.meshSeed;
        T.Properties.UserData.Defined = ~isnan(T{:, T.Properties.UserData.OrderColumns});
        T.Properties.UserData.Finite = isfinite(T{:, T.Properties.UserData.OrderColumns});
        resultIndex = resultIndex+1;
        result{resultIndex} = T;
        if options.write
            prefix = string(sprintf('%s_tau0%.0e_ref%dx%d', study(s).name, tau0, refNx, refModes));
            report = struct('Reference', refReport, 'ReferenceCheck', checkReport, 'Levels', {runReports});
            mdemat.custom.execution.writeStudyTables(outDir, T, prefix=prefix, ...
                report=report, metadata=T.Properties.UserData, overwrite=options.overwrite);
        end
    end
end

state = st;
if options.write, fprintf('\n[M] Results written to %s\n', outDir); end

%% ========================================================================
%% LOCAL FUNCTIONS
%% ========================================================================


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

output = plasmaStudyResult("plasmaReferenceStudy",options,state,result);
if exist('caseOptions','var')&&isfield(caseOptions,'referencePreview')
    output.Details.References=caseOptions.referencePreview;
    output.Details.ReferenceStatus=caseOptions.referencePreviewStatus;
end

end

function [state, report] = runOne(cfg, nx, nModes, options,observePrimary)
    if nargin<5,observePrimary=false;end
    cfg.nx = nx;
    cfg.nh = nModes;   % hermite(1, nh) builds nh modes
    fprintf('[M] Run nx = %4d (%4d cells), nModes = %4d ... ', ...
        nx, nx/2, nModes);
    runClock = tic;
    [scheme, state] = buildProblem(cfg, options);
    if observePrimary,plasmaObservation(scheme,options);end
    [state, report] = scheme.run(state);
    assert(abs(scheme.TDisc.Time.Now - cfg.tFinal) <= ...
        100*eps(max(1, cfg.tFinal)), 'Run did not reach the final time.');
    assert(size(state.Dofs.D, 2) == nModes, ...
        'Expected %d Hermite modes, got %d.', nModes, size(state.Dofs.D, 2));
    fprintf('%.1f s\n', toc(runClock));
end

function e = crossMeshModeErrors(ref, st, fieldName, density)
    % Common physical integration includes every interface of both meshes.
    samples = mdemat.common.fem.intervalComparisonSamples( ...
        ref.XDisc,ref.Dofs.(fieldName),st.XDisc,st.Dofs.(fieldName),density);
    U = reshape(samples.Fine,[],size(ref.Dofs.(fieldName),2));
    V = reshape(samples.Coarse,[],size(st.Dofs.(fieldName),2));
    n = max(size(U,2),size(V,2));
    U(:,end+1:n) = 0; V(:,end+1:n) = 0;
    report = mdemat.utils.analyze.weightedError(U.',V.',samples.Weights);
    e = report.ComponentL2.';
end

function o = orders(e, nxs)
    o = nan(size(e));
    for i = 2:numel(e)
        if e(i-1) > 0 && e(i) > 0 && isfinite(e(i-1)) && isfinite(e(i))
            o(i) = (log(e(i-1))-log(e(i)))/log(nxs(i)/nxs(i-1));
        end
    end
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
    if isfield(options,'referencePreview')
        plot=scheme.Observation.Plot;
        for k=1:numel(options.referencePreview)
            packet=options.referencePreview(k);field=extractAfter(packet.TargetViewId,"kinetic:State:");field=extractBefore(field,":");
            name="NumericalReference"+k;
            plot.FixedData.(name)=struct('Type','fixed','Data',struct(char(field),packet.Samples), ...
                'Time',packet.Time,'Label',packet.Label);
            plot.DatasetTypes.(name)='fixed';
        end
        scheme.setObservation('plot',plot);
    end
end

%% ---- Problem data (identical to plasmaTimeStudy.m) --------------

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
    c = 2*config.L / integral( ...
        @(x) exp(-phiInfImpl(config, x)/config.T0), -config.L, config.L);
end

function identity = studyIdentity(config, options)
% Scalar model values and callback slots are compared; callback code is bound
% explicitly by this named study and is never serialized or certified.
identity = struct('Study',mfilename,'DefinitionRevision',4, ...
    'MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
    'Configuration',mdemat.internal.checkpoint.checkpointConfiguration(config,modelKeys=setdiff(fieldnames(config),{'timer','visualizer','analyzer','verbose','paths','components','exact','errorTypes','eId','titlePrefix','title','plotOptions','linearAssemblyMaxBytes'},'stable')));
end
