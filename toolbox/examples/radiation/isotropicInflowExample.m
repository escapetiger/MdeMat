function result = isotropicInflowExample(options)
%ISOTROPICINFLOWEXAMPLE Radiation study with explicit mesh and output policy.
%   R=isotropicInflowExample(meshType="unstructured",meshSeed=7,plot=true)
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
    options.macroModes (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.microOrdinates (1,:) double {mustBeInteger,mustBeFinite,mustBeNonnegative,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
options = radiationOptions(options,optionInfo);
cases = {};

study=struct('Orders',options.orders,'Epsilon',options.epsilon);
validateattributes(study.Orders,{'numeric'},{'vector','nonempty','integer','>=',1,'<=',3});
state = []; result = [];

%==========================================================================
% FileName: isotropicInflowExample
% Author: Yi CAI
% Description:
%   Isotropic Dirichlet boundary condition test for radiation transport.
%==========================================================================


%% EXECUTION

% Common configuration file
config = radiationConfig(options);

% Problem setup
reduction='t';if options.velocityReduction=="symmetry",reduction='s';end
config.id=sprintf('ex02_%dd%s',options.dimension,reduction);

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

% Spatial domain [0, L]^d (not symmetric)
config.L=options.domainLength;
config.xBBox = repmat([0, config.L], 1, config.nDims);
config.nx=axisCounts(options.resolution,config.nDims);

% Physical parameters
config.decomposition=options.decomposition;
config.timeScale=options.timeScale;
config.scatteringScale=options.scatteringScale;
config.absorptionScale=options.absorptionScale;

% The declared angular counts govern the actual representation.
config.nu=options.macroModes;config.nv=options.microOrdinates;

% Checkpoint information
config.ckptDir = mdemat.utils.environment.outputDirectory('radiation_isotropicInflowExample', options.outputDirectory);
config.ckptDir = fullfile(config.ckptDir,char(options.meshType),sprintf('seed%d',options.meshSeed));
if options.write && ~options.overwrite && ~isempty(dir(fullfile(config.ckptDir, '*.pdf')))
    error('mdemat:execution:OutputExists', 'Choose an empty run directory or enable Overwrite.');
end
config.ckptTimeStamps=options.checkpointTimes;
config.verbose=options.verbosity;
config.tFinal=options.finalTime;
config.cfl=options.cfl;
config.dt=options.dt;


% Parameter sweep
override = options.overwrite;
order = study.Orders;
epsilon = study.Epsilon;
for k = 1:length(epsilon)
    plt = struct();
    plt.Figures = struct();
    plt.Write = options.write;
    plt.legend = {};
    plt.time = config.tFinal;
    switch config.nDims
        case 1
            plt.styleOptions = mdemat.utils.visual.plotStyle();
        case 2
            plt.styleOptions = mdemat.utils.visual.plotStyle();
    end

    config.epsilon = epsilon(k);
    config.ckptPostfix = sprintf('epsilon%.0e', epsilon(k));

    %< Reference
    config.ckptPrefix = [upper(config.schemeName), num2str(1)];
    switch config.id
        case 'ex02_1ds'
            config.ckptPrefix = strjoin({'ID1DS', config.ckptPrefix}, '_');
        case 'ex02_2dt'
            config.ckptPrefix = strjoin({'ID2DT', config.ckptPrefix}, '_');
    end
    if ~isempty(plt.time) && ~override
        timeStr = sprintf('t%.17g', plt.time);
        timeStr = strrep(timeStr, '.', 'p');
        fileName = sprintf('%s_state_%s_%s.mat', config.ckptPrefix, config.ckptPostfix, timeStr);
    else
        fileName = sprintf('%s_state_%s.mat', config.ckptPrefix, config.ckptPostfix);
    end
    fileName = fullfile(config.ckptDir, fileName);

    if options.write && exist(fileName, 'file') && ~override
        loadOptions = options;
        loadOptions.loadFile = fileName;
        [config, ~, state, result] = run(config, loadOptions);
        cases{end+1} = radiationCase(config,state,result);
        plt.style = 'line';
        plt.legend{end+1} = 'REF';
        plt.colorIdx = 1;
        plt.markerIdx = 1;
        switch state.NXDims
            case 1
                plt.figIdx = 2;
                if options.plot, plt = plotDensity1d(config, state, plt); end
            case 2
                plt.figIdx = 1;
                if options.plot, plt = plotDensity2d(config, state, plt); end
        end
    end

    %< Numeric
    for j = 1:length(order)
        switch config.nDims
            case 1
                plt.figIdx = 2;
            case 2
                plt.figIdx = j + 1;
        end
        switch order(j)
            case 1
                config.tOdeIntName = 'ssprk3';
                config.xBasisOrder = 1;
                % P0 space with SSPRK3 in time. Oscillatory hybrid modes
                % require its RK stability region; this transport-scale
                % candidate is not a discrete positivity theorem.
                h=config.L./config.nx;
                if options.integrator=="auto"&&~ismember("dt",string(options.optionInfo.OverrideKeys))
                    config.dt=min(config.dt,0.5/(sum(1./h)+1));
                end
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
            case 'ex02_1ds'
                config.ckptPrefix = strjoin({'ID1DS', config.ckptPrefix}, '_');
            case 'ex02_2dt'
                config.ckptPrefix = strjoin({'ID2DT', config.ckptPrefix}, '_');
        end

        if ~isempty(plt.time) && ~override
            timeStr = sprintf('t%.17g', plt.time);
            timeStr = strrep(timeStr, '.', 'p');
            fileName = sprintf('%s_state_%s_%s.mat', config.ckptPrefix, config.ckptPostfix, timeStr);
        else
            fileName = sprintf('%s_state_%s.mat', config.ckptPrefix, config.ckptPostfix);
        end
        fileName = fullfile(config.ckptDir, fileName);

        if options.write && exist(fileName, 'file') && ~override
            loadOptions = options;
        loadOptions.loadFile = fileName;
        [config, ~, state, result] = run(config, loadOptions);
        cases{end+1} = radiationCase(config,state,result);
        else
            [config, ~, state, result] = run(config, options);
            cases{end+1} = radiationCase(config,state,result);
            if options.write
                mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config,options), ...
                createDirectory=true, overwrite=logical(override));
            end
        end

        if config.verbose >= 2
            plt.style = 'scatter';
            plt.legend{end+1} = sprintf('MMDG%d', order(j));
            plt.colorIdx = j+1;
            plt.markerIdx = j;
            switch state.NXDims
                case 1
                    if options.plot, plt = plotDensity1d(config, state, plt); end
                case 2
                    if options.plot, plt = plotDensity2d(config, state, plt); end
            end
        end
    end
end

%% SIMULATION


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

result = radiationResult("isotropicInflowExample",options,state,result,cases);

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


% Scattering and absorption
config.scattering = fScattering(config);
config.absorption = [];
config.source = [];

% Initial and boundary conditions
config.ic = fInit(config);
config.bc = fBc(config);
config.exact = [];


% Construct and configure scheme
switch config.schemeName
    case 'mmdg'
        schemeConfig=radiationCheckpointConfig(config,options);
        scheme = mdemat.application.radiation.MmDgScheme(config=schemeConfig);
end

% Configure visualizer
plotOptions = scheme.Observation.Plot;
plotOptions.PointsPerDimension = mdemat.utils.visual.samplingResolution(config.xBasisOrder-1);
plotOptions.Times = linspace(0, scheme.getConfig('tFinal'), 10+1);
if ~isempty(plotSchedule.RequestedTimes),plotOptions.Times=plotSchedule.RequestedTimes;end
plotOptions.MaxFrameRate=options.frameRate;
plotOptions.Components = struct('U', [], 'G', [], 'F', 1);
plotOptions.DatasetTypes.(scheme.getConfig('sId')) = 'numeric';
switch config.nDims
    case 1
        if options.plot, plotOptions.Modes{end+1} = '1d'; end
    case 2
        if options.plot, plotOptions.Modes{end+1} = '2d'; end
        if options.plot, plotOptions.Modes{end+1} = 'slice1d'; end
end
scheme.setObservation('plot', plotOptions);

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
if isfield(options, 'loadFile')
    prototype = scheme.initialize(state);
    [state, provenance] = mdemat.custom.execution.loadStudyState(options.loadFile, prototype, ...
        identity=studyIdentity(config,options), expectedTime=config.tFinal);
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History, ...
        'finalTime',state.History.time(end),'Reuse',provenance);
else
    [state, runReport] = scheme.run(state);
    result = mdemat.custom.execution.studyResult(scheme, state);
    result.RunReport = runReport;
    if options.write
        file = fullfile(config.ckptDir, ...
            [char(config.ckptPrefix), '_run_', char(config.ckptPostfix), '.json']);
        mdemat.utils.io.writeRecord(file, runReport, ...
            createDirectory=true, overwrite=options.overwrite);
    end
end
end

%% HELPER FUNCTIONS

function h = fInit(config)
h = @(x, v) fInitImpl(x, v, config);
end

function f = fInitImpl(x, ~, ~)
f = zeros(1, size(x, 2));
end

function h = fBc(config)
h = @(x, v, t) fBcImpl(x, v, t, config);
end

function f = fBcImpl(x, ~, ~, config)
E = config.E;
L = config.L;
fL = 1; % Value at x = 0
fR = 0; % Value at x = L
f = (any(x == 0, 1) .* fL + any(x == L, 1) .* fR) .* E;
end

function h = fScattering(config)
h = @(x) fScatteringImpl(x, config);
end

function C = fScatteringImpl(x, ~)
C = ones(1, size(x, 2));
end


function plt = plotDensity1d(config, state, plt)
[~, plt.Figures] = mdemat.utils.visual.namedFigure(plt.Figures, sprintf('window_%d', plt.figIdx));
ax = gca;

x = state.XDisc.Mesh.collocate(0);
if config.nu > 0
    density = state.XDisc.eval(0, state.Dofs.U(:, 1));
else
    w = state.VDisc.Rhs.Projection.Weights;
    v = state.VDisc.Rhs.Projection.Nodes;
    F = state.XDisc.eval(0, state.Dofs.F);
    F = state.VDisc.Rhs.eval(v, F.');
    density = F * w(:);
end
hold(ax, 'on');
switch plt.style
    case 'line'
        style = namedargs2cell(mdemat.utils.visual.curveStyle(plt.styleOptions, ...
            plt.colorIdx, plt.markerIdx, kind="line"));
    case 'scatter'
        style = namedargs2cell(mdemat.utils.visual.curveStyle(plt.styleOptions, ...
            plt.colorIdx, plt.markerIdx, kind="scatter"));
end
line = plot(x, density, style{:});
set(line, 'LineWidth', 3, 'MarkerSize', 8);
leg = legend(ax, plt.legend);
set(leg, 'Location', plt.styleOptions.LegendLocation);
set(leg, 'FontSize', plt.styleOptions.LegendFontSize);
set(leg, 'Interpreter', 'latex');
hold(ax, 'off');
xlim([0, 1]);
xl = xlabel('x');
set(ax, 'FontSize', plt.styleOptions.FontSize);
set(xl, 'FontSize', plt.styleOptions.AxisLabelFontSize);
ti = title('Density');
set(ti, 'FontSize', plt.styleOptions.TitleFontSize);
if ~isempty(plt.time)
    timeStr = sprintf('t%.17g', plt.time);
    timeStr = strrep(timeStr, '.', 'p');
    fileName = sprintf('%s_density_%s_%s.pdf', config.ckptPrefix, config.ckptPostfix, timeStr);
else
    fileName = sprintf('%s_density_%s.pdf', config.ckptPrefix, config.ckptPostfix);
end
fileName = fullfile(config.ckptDir, fileName);
if plt.Write, exportgraphics(ax, fileName, 'ContentType', 'vector'); end
end

function plt = plotDensity2d(config, state, plt)

[~, plt.Figures] = mdemat.utils.visual.namedFigure(plt.Figures, sprintf('window_%d', plt.figIdx));
ax = gca;
radiationDensityPlot(ax,state,plt.styleOptions);
xl = xlabel(ax, 'x');
yl = ylabel(ax, 'y');
set(ax, 'FontSize', plt.styleOptions.FontSize);
set(xl, 'FontSize', plt.styleOptions.AxisLabelFontSize);
set(yl, 'FontSize', plt.styleOptions.AxisLabelFontSize);
colormap(ax, plt.styleOptions.ColorMap);
colorbar(ax);
ti = title(sprintf('t = %.2f', plt.time));
set(ti, 'FontSize', plt.styleOptions.TitleFontSize);
if ~isempty(plt.time)
    timeStr = sprintf('t%.17g', plt.time);
    timeStr = strrep(timeStr, '.', 'p');
    fileName = sprintf('%s_density_%s_%s.pdf', config.ckptPrefix, config.ckptPostfix, timeStr);
else
    fileName = sprintf('%s_density_%s.pdf', config.ckptPrefix, config.ckptPostfix);
end
fileName = fullfile(config.ckptDir, fileName);
if plt.Write, exportgraphics(ax, fileName, 'ContentType', 'vector'); end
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
