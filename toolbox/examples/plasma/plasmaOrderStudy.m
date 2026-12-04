function output = plasmaOrderStudy(options)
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
    options.tau0 (1,1) double {mustBeReal,mustBePositive,mustBeNonempty}
    options.epsilon (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.runTests (1,1) struct
    options.nxList (1,:) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeNonempty}
    options.parityModes (1,:) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeNonempty}
    options.initialModes (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.splitMode (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.dtMeshes (1,:) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeNonempty}
    options.tailMeshes (1,:) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeNonempty}
    options.tailModes (1,1) double {mustBeInteger,mustBeFinite,mustBePositive}
    options.density (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% Keep the model/study configuration contract local to this research case.
options = plasmaOptions(options,optionInfo);
options.beforeFigures = [];
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
state = []; result = {};
%==========================================================================
% FileName: plasmaOrderStudy.m
% Description:
%   Diagnostics for the spatial order of the AP-DG-Hermite scheme on the
%   ex01ldh Landau damping test (same setting as plasmaConvergenceStudy.m).
%
%   TEST 1 (parity)  : fixed number of Hermite modes, refine h only.
%                      Compare an even and an odd number of modes.
%                      Expected (P1, alternating fluxes): even -> 2,
%                      odd -> 1.
%   TEST 2 (joint)   : refine h and double the number of modes (as in
%                      ApHermiteState.refine). Report the full phase-space
%                      error and its split into modes k < kSplit and
%                      k >= kSplit.
%   TEST 3 (dt)      : on the finest levels of TEST 2, halve dt and
%                      measure how much the solution moves, compared with
%                      the spatial error. Also redo TEST 2 with dt ~ h.
%   TEST 4 (tail)    : L2 norm of each Hermite mode ||D_k|| at the final
%                      time for several meshes (filamentation tail).
%
%   All errors use consecutive levels (fine vs. coarse, factor 2 in h)
%   with the common physical sampling plan; missing coarse modes are
%   zero-padded within the explicitly shared Hermite basis.
%
%   Number of modes convention: hermite(1, nModes) builds nModes modes
%   D_0..D_{nModes-1}, i.e. N_H = nModes - 1.
%==========================================================================


%% RESOLVED EXPERIMENT PARAMETERS
study=struct('RunTests',options.runTests,'NxList',options.nxList,'ParityModes',options.parityModes, ...
    'InitialModes',options.initialModes,'SplitMode',options.splitMode,'DtMeshes',options.dtMeshes, ...
    'TailMeshes',options.tailMeshes,'TailModes',options.tailModes,'Density',options.density);
tau0=options.tau0;delta=options.amplitude;tFinal=options.finalTime;dt0=options.dt;
assert(isstruct(study.RunTests) && isscalar(study.RunTests) && ...
    isequal(sort(fieldnames(study.RunTests)),sort({'parity';'joint';'dt';'tail'})) && ...
    all(structfun(@(value)islogical(value)&&isscalar(value),study.RunTests)), ...
    'mdemat:examples:DiagnosticBranches','RunTests must declare parity/joint/dt/tail logical scalars.');
runTest=study.RunTests; nxList=study.NxList; parityModes=study.ParityModes;
nModes0=study.InitialModes; kSplit=study.SplitMode; nxDt=study.DtMeshes;
nxTail=study.TailMeshes; nModesTail=study.TailModes; density=study.Density;
assert(isvector(nxList) && numel(nxList)>=2 && all(nxList>0) && ...
    all(nxList==fix(nxList)) && all(nxList(2:end)==2*nxList(1:end-1)), ...
    'mdemat:examples:MeshLevels','NxList requires consecutive doubling and at least two meshes.');
outDir = mdemat.utils.environment.outputDirectory('plasma_plasmaOrderStudy', ...
    options.outputDirectory);

%% COMMON CONFIGURATION (same validated equilibrium family as plasmaConvergenceStudy)
config0 = plasmaConfig(options);
config0.schemeName = 'apdghs'; % This study explicitly constructs ApDghsScheme.

config0.id = char(options.modelVariant);
config0.nDims = 1;
% The resolved study controls determine each physical discretization.
% Individual diagnostic cases still select their explicit nxList labels.
config0.nx = nxList(1);
config0.L = options.domainLength;
config0.xBBox = [0, config0.L];
if options.modelVariant=="ex01ldi",config0.xBBox=[-config0.L,config0.L];end
config0.kappa = plasmaWaveNumber(config0,options);
config0.T0 = options.temperature;
config0.delta = options.amplitude;
config0.epsilon = options.epsilon(1);
config0.tau0 = options.tau0(1);
config0.tau = config0.tau0 * config0.epsilon;
config0.tFinal = options.finalTime;
config0.vBBox = options.velocityBounds;
config0.ckptTimeStamps = options.checkpointTimes;
config0.bc = [];
config0.exact = [];
config0.verbose = options.verbosity;
config0.cfl = options.cfl;
config0.dt = options.dt;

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
tFinal=config0.tFinal; dt0=config0.dt; tau0=config0.tau0;



resultCount = double(runTest.parity)*numel(parityModes) + double(runTest.joint) + ...
    2*double(runTest.dt) + double(runTest.tail);
result = cell(1,resultCount);
resultIndex = 0;

fprintf('[M] xBasisOrder = %d (%s), tSplit = %s, dt0 = %g, tau0 = %g\n', ...
    config0.xBasisOrder, config0.xBasisType, config0.tSplitName, dt0, tau0);

% Cache of final states, keyed by (nx, nModes, dt), so that runs shared
% between tests are only computed once.
cache = containers.Map('KeyType', 'char', 'ValueType', 'any');
% Select one primary numerical trajectory before running any cached studies.
% If another study computes this state first, that real solve is observed;
% a cache hit never fabricates an additional time history.
if options.plot
    selected=[];
    if runTest.tail,selected=[nxTail(end),nModesTail,dt0];
    elseif runTest.dt
        selected=[nxList(end),nModes0*2^(numel(nxList)-1),dt0*nxList(1)/nxList(end)];
    elseif runTest.joint,selected=[nxList(end),nModes0*2^(numel(nxList)-1),dt0];
    elseif runTest.parity,selected=[nxList(end),parityModes(end),dt0];end
    options.observationKey="";
    if ~isempty(selected),options.observationKey=string(sprintf('nx%d_nm%d_dt%.6e',selected));end
end


%% TEST 1: PARITY OF THE NUMBER OF MODES (h-refinement only)
if runTest.parity
    fprintf('\n===== TEST 1: fixed number of modes, refine h only =====\n');
    for nModes = parityModes
        nxs = nxList;
        nms = repmat(nModes, size(nxs));
        dts = repmat(dt0, size(nxs));
        [states, cache, runReport] = runLevels(config0, nxs, nms, dts, cache, options);
        T = levelTable(states, nxs, nms, dts, kSplit, density, config0, options);
        fprintf('\n-- nModes = %d (N_H = %d, %s) --\n', nModes, nModes-1, ...
            ternary(mod(nModes, 2) == 0, 'even #modes', 'odd #modes'));
        disp(T);
        resultIndex = resultIndex+1;
        result{resultIndex} = T;
        if options.write
            mdemat.custom.execution.writeStudyTables(outDir, T, ...
                prefix=string(sprintf('test1_parity_nModes%d', nModes)), ...
                report=runReport, metadata=T.Properties.UserData, ...
                overwrite=options.overwrite);
        end
    end
end

%% TEST 2: JOINT REFINEMENT (h and number of modes)
if runTest.joint
    fprintf('\n===== TEST 2: joint refinement (h, nModes doubled) =====\n');
    nxs = nxList;
    nms = nModes0 * 2.^(0:numel(nxs)-1);
    dts = repmat(dt0, size(nxs));
    [states, cache, runReport] = runLevels(config0, nxs, nms, dts, cache, options);
    T = levelTable(states, nxs, nms, dts, kSplit, density, config0, options);
    disp(T);
    resultIndex = resultIndex+1;
    result{resultIndex} = T;
    if options.write
        mdemat.custom.execution.writeStudyTables(outDir, T, prefix="test2_joint_dtFixed", ...
            report=runReport, metadata=T.Properties.UserData, ...
            overwrite=options.overwrite);
    end
end

%% TEST 3: TIME-STEP SENSITIVITY ON THE FINEST LEVELS
if runTest.dt
    fprintf('\n===== TEST 3a: dt sensitivity on finest joint levels =====\n');
    rows = cell(numel(nxDt),8);
    sensitivityReports = cell(1, numel(nxDt));
    sensitivityIndex = 0;
    for nx = nxDt
        nModes = nModes0 * nx / nxList(1);
        dtsLoc = dt0 ./ [1, 2, 4];
        [st, cache, runReport] = runLevels(config0, repmat(nx, 1, 3), ...
            repmat(nModes, 1, 3), dtsLoc, cache, options);
        sensitivityIndex = sensitivityIndex+1;
        sensitivityReports{sensitivityIndex} = runReport;
        % Same mesh, same modes: plain per-mode L2 differences.
        e12 = sameSpaceModeErrors(st{1}, st{2}, 'D', density);
        e24 = sameSpaceModeErrors(st{2}, st{3}, 'D', density);
        rows(sensitivityIndex, :) = {nx, nModes, dtsLoc(1), norm(e12), norm(e24), ...
            observedOrder(norm(e12), norm(e24)), ...
            norm(e12(1:min(kSplit, end))), norm(e12(kSplit+1:end))};
    end
    T3 = cell2table(rows, 'VariableNames', {'nx', 'nModes', 'dt', ...
        'diff_dt_dt2', 'diff_dt2_dt4', 'TimeOrder', ...
        'diff_dt_dt2_kLow', 'diff_dt_dt2_kHigh'});
    T3.Properties.UserData = diagnosticIdentity(config0, density, kSplit, options);
    T3.Properties.UserData.Fields = {'D'};
    T3.Properties.UserData.Comparison = 'same-space time-step differences';
    T3.Properties.UserData.Reference = 'accepted solutions at dt/2 and dt/4; no extrapolation';
    T3.Properties.UserData.TimeSteps = T3.dt./[1, 2, 4];
    T3.Properties.UserData.ComponentIds = arrayfun(@(count) 1:count, T3.nModes.', 'UniformOutput', false);
    T3.Properties.UserData.OrderColumns = {'TimeOrder'};
    T3.Properties.UserData.ErrorColumns = {'diff_dt_dt2','diff_dt2_dt4','diff_dt_dt2_kLow','diff_dt_dt2_kHigh'};
    T3.Properties.UserData.PlotXAxis = 'nx';
    T3.Properties.UserData.PlotScale = 'loglog';
    T3.Properties.UserData.Defined = ~isnan(T3.TimeOrder);
    T3.Properties.UserData.Finite = isfinite(T3.TimeOrder);
    disp(T3);
    resultIndex = resultIndex+1;
    result{resultIndex} = T3;
    fprintf(['    Compare diff_dt_dt2 with the spatial error of TEST 2 at the ', ...
        'same level.\n    If comparable, dt0 pollutes the spatial order.\n']);
    if options.write
        mdemat.custom.execution.writeStudyTables(outDir, T3, prefix="test3a_dt_sensitivity", ...
            report=struct('Groups', {sensitivityReports}), metadata=T3.Properties.UserData, ...
            overwrite=options.overwrite);
    end

    fprintf('\n===== TEST 3b: joint refinement with dt ~ h =====\n');
    nxs = nxList;
    nms = nModes0 * 2.^(0:numel(nxs)-1);
    dts = dt0 * nxList(1) ./ nxs;   % dt halves with h
    [states, cache, runReport] = runLevels(config0, nxs, nms, dts, cache, options);
    T = levelTable(states, nxs, nms, dts, kSplit, density, config0, options);
    disp(T);
    resultIndex = resultIndex+1;
    result{resultIndex} = T;
    if options.write
        mdemat.custom.execution.writeStudyTables(outDir, T, prefix="test3b_joint_dtScaled", ...
            report=runReport, metadata=T.Properties.UserData, ...
            overwrite=options.overwrite);
    end
end

%% TEST 4: HERMITE TAIL ||D_k|| AT FINAL TIME
if runTest.tail
    fprintf('\n===== TEST 4: Hermite spectrum of the numerical solution =====\n');
    nxs = nxTail;
    nms = repmat(nModesTail, size(nxs));
    dts = repmat(dt0, size(nxs));
    [states, cache, runReport] = runLevels(config0, nxs, nms, dts, cache, options);

    k = (0:nModesTail-1).';
    S = table(k);
    exact = delta * (config0.kappa*tFinal).^k ./ sqrt(factorial(k)); % free-streaming size
    S.freeStreamingEstimate = exact;
    if options.plot
        mdemat.utils.visual.createFigure(name="Hermite tail", makeCurrent=true); hold on;
    end
    for i = 1:numel(nxs)
        nk = modeNorms(states{i}, 'D', density);
        nk(1) = NaN;  % D_0 contains the equilibrium; not part of the tail
        S.(sprintf('nx%d', nxs(i))) = nk(:);
        if options.plot, semilogy(k, nk, 'o-', 'DisplayName', sprintf('nx = %d', nxs(i))); end
    end
    if options.plot
        semilogy(k(2:end), exact(2:end), 'k--', 'DisplayName', '\delta(\kappa t)^k/\surd k!');
        set(gca, 'YScale', 'log');
        xlabel('k'); ylabel('||D_k||_{L^2}'); legend('Location', 'best'); grid on;
        title(sprintf('nModes = %d, t = %g', nModesTail, tFinal));
        hold off;
    end
    S.Properties.UserData = diagnosticIdentity(config0, density, kSplit, options);
    S.Properties.UserData.Fields = {'D'};
    S.Properties.UserData.Comparison = 'per-Hermite-mode spatial L2 norm';
    S.Properties.UserData.Reference = 'free-streaming size estimate; not an exact solution';
    S.Properties.UserData.ComponentReduction = 'none; one Hermite mode per row';
    S.Properties.UserData.HermiteIndices = k;
    S.Properties.UserData.ExcludedHermiteIndices = 0;
    S.Properties.UserData.Nx = nxs;
    S.Properties.UserData.TimeSteps = dts;
    S.Properties.UserData.ValueColumns = S.Properties.VariableNames(2:end);
    S.Properties.UserData.PlotXAxis = 'k';
    S.Properties.UserData.PlotScale = 'semilogy';
    S.Properties.UserData.PlotRows = find(~ismember(k,S.Properties.UserData.ExcludedHermiteIndices));
    S.Properties.UserData.Defined = ~isnan(S{:, 2:end});
    S.Properties.UserData.Finite = isfinite(S{:, 2:end});
    disp(S(1:8:end, :));
    resultIndex = resultIndex+1;
    result{resultIndex} = S;
    fprintf(['    If ||D_k|| is far above the free-streaming estimate and ', ...
        'scales like h (not h^2),\n    the tail is spatial error carried ', ...
        'into the high modes.\n']);
    if options.write
        mdemat.custom.execution.writeStudyTables(outDir, S, prefix="test4_tail", ...
            report=runReport, metadata=S.Properties.UserData, ...
            overwrite=options.overwrite);
    end
    if options.write && options.plot
        figureFile = fullfile(outDir, 'test4_tail.fig');
        assert(options.overwrite || ~isfile(figureFile), 'mdemat:io:FileExists', ...
            'Refusing to overwrite %s.', figureFile);
        savefig(figureFile);
    end
end

if options.write, fprintf('\n[M] Results written to %s\n', outDir); end

%% ========================================================================
if ~isempty(cache)
    values = cache.values;
    state = values{end}.State;
end

%% LOCAL FUNCTIONS
%% ========================================================================


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

output = plasmaStudyResult("plasmaOrderStudy",options,state,result);

end

function [states, cache, report] = runLevels(config0, nxs, nms, dts, cache, options)
    % Run (or fetch from cache) the final state for each (nx, nModes, dt).
    states = cell(numel(nxs), 1);
    reports = cell(1, numel(nxs));
    reused = false(1, numel(nxs));
    for i = 1:numel(nxs)
        key = sprintf('nx%d_nm%d_dt%.6e', nxs(i), nms(i), dts(i));
        if isKey(cache, key)
            cached = cache(key);
            states{i} = cached.State;
            reports{i} = cached.RunReport;
            reused(i) = true;
            continue;
        end
        cfg = config0;
        cfg.nx = nxs(i);
        cfg.nh = nms(i);       % hermite(1, nh) builds nh modes
        cfg.dt = dts(i);
        cfg.cfl = [];
        fprintf('[M] Run nx = %4d, nModes = %4d, dt = %.3e ... ', ...
            nxs(i), nms(i), dts(i));
        runClock = tic;
        [scheme, state] = buildProblem(cfg, options);
        if options.plot&&isfield(options,'observationKey')&&string(key)==options.observationKey
            plasmaObservation(scheme,options);
        end
        [state, reports{i}] = scheme.run(state);
        tReached = scheme.TDisc.Time.Now;
        assert(abs(tReached - cfg.tFinal) <= 100*eps(max(1, cfg.tFinal)), ...
            'Run did not reach the final time.');
        assert(size(state.Dofs.D, 2) == nms(i), ...
            'Expected %d Hermite modes, got %d.', nms(i), size(state.Dofs.D, 2));
        fprintf('%.1f s\n', toc(runClock));
        states{i} = state;
        cache(key) = struct('State', state, 'RunReport', reports{i});
    end
    report = struct('Levels', {reports}, 'Reused', reused, ...
        'Nx', nxs, 'Modes', nms, 'TimeSteps', dts);
end

function T = levelTable(states, nxs, nms, dts, kSplit, density, config, options)
    % Errors between consecutive levels, split by Hermite mode range.
    n = numel(states) - 1;
    eAll = zeros(n, 1); eLow = zeros(n, 1); eHigh = zeros(n, 1);
    ePsi = zeros(n, 1); eQ = zeros(n, 1);
    for i = 1:n
        e = richardsonModeErrors(states{i+1}, states{i}, 'D', density);
        eAll(i) = norm(e);
        eLow(i) = norm(e(1:min(kSplit, end)));
        eHigh(i) = norm(e(kSplit+1:end));
        ePsi(i) = norm(richardsonModeErrors(states{i+1}, states{i}, 'Psi', density));
        eQ(i) = norm(richardsonModeErrors(states{i+1}, states{i}, 'Q', density));
    end
    level = arrayfun(@(i) sprintf('(%d,%d)->(%d,%d)', nxs(i), nms(i), ...
        nxs(i+1), nms(i+1)), (1:n).', 'UniformOutput', false);
    T = table(level, dts(1:n).', eAll, orders(eAll), eLow, orders(eLow), ...
        eHigh, orders(eHigh), ePsi, orders(ePsi), eQ, orders(eQ), ...
        'VariableNames', {'level', 'dt', 'D_all', 'O_all', ...
        sprintf('D_k_lt_%d', kSplit), 'O_low', ...
        sprintf('D_k_ge_%d', kSplit), 'O_high', 'Psi', 'O_Psi', 'Q', 'O_Q'});
    % Retain the actual coarse controls for error plots. A consecutive-level
    % label is categorical, and a fixed dt is not a spatial refinement axis.
    T.nx=nxs(1:n).';
    T.nModes=nms(1:n).';
    identity = diagnosticIdentity(config, density, kSplit, options);
    identity.Comparison = 'consecutive spatial/mode levels';
    identity.Reference = 'next finer accepted solution; shared Hermite basis; absent coarse modes zero-padded';
    identity.Nx = nxs;
    identity.Modes = nms;
    identity.TimeSteps = dts;
    identity.ComponentIds = arrayfun(@(count) 1:count, nms(2:end), 'UniformOutput', false);
    identity.LowComponentIds = arrayfun(@(count) 1:min(kSplit, count), nms(2:end), 'UniformOutput', false);
    identity.HighComponentIds = arrayfun(@(count) kSplit+1:count, nms(2:end), 'UniformOutput', false);
    identity.OrderColumns = {'O_all', 'O_low', 'O_high', 'O_Psi', 'O_Q'};
    identity.ErrorColumns = {'D_all',sprintf('D_k_lt_%d',kSplit),sprintf('D_k_ge_%d',kSplit),'Psi','Q'};
    identity.PlotXAxis = 'nx';
    identity.PlotScale = 'loglog';
    identity.Defined = ~isnan(T{:, identity.OrderColumns});
    identity.Finite = isfinite(T{:, identity.OrderColumns});
    T.Properties.UserData = identity;
end

function identity = diagnosticIdentity(config, density, kSplit, options)
    identity = struct('Study', 'plasma/plasmaOrderStudy', ...
        'MeshType',options.meshType,'MeshSeed',options.meshSeed, ...
        'Fields', {{'D', 'Psi', 'Q'}}, 'SpatialNorm', 'L2', ...
        'ComponentReduction', 'Euclidean l2 of component spatial L2 norms', ...
        'HermiteIndexOrigin', 0, 'ComponentIdOrigin', 1, 'ModeSplit', kSplit, ...
        'Density', density, 'FinalTime', config.tFinal, 'Tau0', config.tau0,'Epsilon',config.epsilon);
end

function e = richardsonModeErrors(fine, coarse, fieldName, density)
    % Same-Hermite-basis interlevel L2 difference; missing coarse modes are
    % zero. No Richardson extrapolation correction is applied.
    C = fine.Dofs.(fieldName);
    C0 = coarse.Dofs.(fieldName);
    samples = mdemat.common.fem.intervalComparisonSamples( ...
        fine.XDisc,C,coarse.XDisc,C0,density);
    U = reshape(samples.Fine,[],size(C,2));
    U0 = reshape(samples.Coarse,[],size(C0,2));
    n = size(U, 2);
    assert(size(U0, 2) <= n, 'Coarse has more components than fine.');
    U0(:, size(U0, 2)+1:n) = 0;
    report = mdemat.utils.analyze.weightedError(U.',U0.',samples.Weights);
    e = report.ComponentL2.';
end

function e = sameSpaceModeErrors(a, b, fieldName, density)
    % Per-component L2 difference of two states on the same spaces.
    % Hermite modes are independent scalar coefficient fields. Request one
    % mode per row explicitly; native sampleField defaults to 1-by-points-by-fields.
    space = a.XDisc;
    plan = mdemat.common.fem.samplingPlan(space,ceil(nthroot(density,space.NDims)));
    U = mdemat.common.fem.sampleField(space,a.Dofs.(fieldName),plan,valueLayout="fieldsFirst");
    V = mdemat.common.fem.sampleField(space,b.Dofs.(fieldName),plan,valueLayout="fieldsFirst");
    report = mdemat.utils.analyze.weightedError(U,V,plan.Weights);
    e = report.ComponentL2.';
end

function nk = modeNorms(state, fieldName, density)
    % ||D_k||_{L2(T)} for every component k.
    space = state.XDisc;
    plan = mdemat.common.fem.samplingPlan(space,ceil(nthroot(density,space.NDims)));
    U = mdemat.common.fem.sampleField(space,state.Dofs.(fieldName),plan,valueLayout="fieldsFirst");
    report = mdemat.utils.analyze.weightedError(U,zeros(size(U)),plan.Weights);
    nk = report.ComponentL2.';
end

function o = orders(e)
    o = nan(size(e));
    for i = 2:numel(e)
        o(i) = observedOrder(e(i-1), e(i));
    end
end

function q = observedOrder(e1, e2)
    if e1 > 0 && e2 > 0 && isfinite(e1) && isfinite(e2)
        q = (log(e1)-log(e2))/log(2);
    else
        q = NaN;
    end
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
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
