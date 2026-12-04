function result = beamRadiationExample(options)
%BEAMRADIATIONEXAMPLE Radiation study with explicit mesh and output policy.
%   R=beamRadiationExample(meshType="unstructured",meshSeed=7,plot=true)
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
    options.dimension (1,1) double {mustBeMember(options.dimension,2)}
    options.velocityReduction (1,1) string {mustBeMember(options.velocityReduction,"topology")}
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
    options.epsilon (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.decomposition (1,1) string {mustBeMember(options.decomposition,["","partial","full"])}
    options.timeScale (1,1) double {mustBeReal,mustBeFinite}
    options.scatteringScale (1,1) double {mustBeReal,mustBeFinite}
    options.absorptionScale (1,1) double {mustBeReal,mustBeFinite}
    options.absorption
    options.source
    options.useFilter (1,1) logical
    options.filterType (1,1) string {mustBeMember(options.filterType,["","rot","exp"])}
    options.filterStrength (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeLessThanOrEqual(options.filterStrength,1)}
    options.filterOrder (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.filterCutoff (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative,mustBeLessThanOrEqual(options.filterCutoff,1)}
    options.filterCollisionRate (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.usePositivityLimiter (1,1) logical
    options.positivityLimiterType (1,1) string {mustBeMember(options.positivityLimiterType,["cutoff","zhang_shu"])}
    options.reference (1,1) logical
    options.numeric (1,1) logical
    options.orders (1,:) double {mustBeInteger,mustBeGreaterThanOrEqual(options.orders,1),mustBeLessThanOrEqual(options.orders,3),mustBeFinite,mustBeNonempty}
    options.velocityPairs double {mustBeReal,mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.referenceResolution (1,:) double {mustBeInteger,mustBeFinite,mustBePositive,mustBeNonempty}
    options.referenceDegree (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.referenceDt (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.referenceIntegrator (1,1) string
    options.referenceMacroModes (1,1) double {mustBeInteger,mustBeFinite,mustBeNonnegative}
    options.referenceMicroOrdinates (1,:) double {mustBeInteger,mustBeFinite,mustBeNonnegative,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
options = radiationOptions(options,optionInfo);
assert((isempty(options.absorption)&&isempty(options.source))||~options.reference, ...
    'mdemat:example:ModifiedReference', ...
    'Nonempty absorption/source modifies the model; set reference=false because the original reference has different coefficients.');
cases = {};



%==========================================================================
% FileName: beamRadiationExample
% Author: Yi CAI
% Description:
%   Beam problem for radiation transport. A directional Gaussian source
%   at the origin emits particles in the +x1 direction through a pure
%   scattering medium with periodic boundary conditions.
%==========================================================================


%% EXECUTION

% Common configuration file
config = radiationConfig(options);

% Problem setup
config.id = 'ex04_2dt';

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
config.xBBox = repmat([-config.L, config.L], 1, config.nDims);

% Physical parameters
config.epsilon = options.epsilon;
config.decomposition=options.decomposition;
config.timeScale=options.timeScale;
config.scatteringScale=options.scatteringScale;
config.absorptionScale=options.absorptionScale;

% Scattering and absorption
config.scattering = fScattering(config);
config.absorption = [];
config.source = fSource(config);

% Initial and boundary conditions
config.ic = fInit(config);
config.bc = [];
config.exact = [];

% Temporal domain
config.tFinal=options.finalTime;

% Checkpoint information
config.ckptDir = mdemat.utils.environment.outputDirectory('radiation_beamRadiationExample', options.outputDirectory);
config.ckptDir = fullfile(config.ckptDir,char(options.meshType),sprintf('seed%d',options.meshSeed));
if options.write && ~options.overwrite && ~isempty(dir(fullfile(config.ckptDir, '*.pdf')))
    error('mdemat:execution:OutputExists', 'Choose an empty run directory or enable Overwrite.');
end
config.ckptTimeStamps=options.checkpointTimes;
config.verbose=options.verbosity;

% Scheme control
config.useFilter=options.useFilter;
config.filterType=options.filterType;
config.filterStrength=options.filterStrength;
config.filterOrder=options.filterOrder;
config.filterCutoff=options.filterCutoff;
config.filterCollisionRate=options.filterCollisionRate;
config.usePositivityLimiter=options.usePositivityLimiter;
config.positivityLimiterType=options.positivityLimiterType;

% Simulation control
study=struct('Reference',options.reference,'Numeric',options.numeric,'Orders',options.orders,'VelocityPairs',options.velocityPairs);
validateattributes(study.Orders,{'numeric'},{'vector','nonempty','integer','>=',1,'<=',3});
assert(islogical(study.Reference) && isscalar(study.Reference) && ...
    islogical(study.Numeric) && isscalar(study.Numeric) && (study.Reference || study.Numeric), ...
    'mdemat:examples:StudyBranches','Enable at least one logical Reference or Numeric branch.');
validateattributes(study.VelocityPairs,{'numeric'},{'2d','nonempty','integer','nonnegative','finite'});
assert(size(study.VelocityPairs,2)>=2 && all(any(study.VelocityPairs>0,2)), ...
    'mdemat:examples:VelocityPairs','Each row must declare a nonempty macro/micro representation.');
enableRef = study.Reference;
overrideRef = options.overwrite;
enableNum = study.Numeric;
overrideNum = options.overwrite;


% Plotting control
plt = struct();
plt.Figures = struct();
plt.Write = options.write;
plt.legend = {};
plt.figIdx = 2;
plt.colorIdx = 1;
plt.markerIdx = 1;
switch config.nDims
    case 2
        plt.styleOptions = mdemat.utils.visual.plotStyle();
end
plt.time = config.tFinal;
plt.slicePostfix = sprintf('epsilon%.0e', config.epsilon);

% Reference
if enableRef
    config.tOdeIntName=char(options.referenceIntegrator);
    config.xBasisOrder=options.referenceDegree+1;
    config.cfl = [];
    config.dt=options.referenceDt;
    config.nx=axisCounts(options.referenceResolution,config.nDims);
    config.nu=options.referenceMacroModes;
    config.nv=options.referenceMicroOrdinates;
    config.ckptPostfix = sprintf('epsilon%.0e', config.epsilon);
    config.ckptPrefix = 'REF';
    switch config.id
        case 'ex04_2dt'
            config.ckptPrefix = strjoin({'BM2DT', config.ckptPrefix}, '_');
    end
    if ~isempty(plt.time) && ~overrideRef
        timeStr = sprintf('t%.17g', plt.time);
        timeStr = strrep(timeStr, '.', 'p');
        fileName = sprintf('%s_state_%s_%s.mat', ...
            config.ckptPrefix, config.ckptPostfix, timeStr);
    else
        fileName = sprintf('%s_state_%s.mat', ...
            config.ckptPrefix, config.ckptPostfix);
    end
    fileName = fullfile(config.ckptDir, fileName);

    if options.write && exist(fileName, 'file') && ~overrideRef
        loadOptions = options;
        loadOptions.loadFile = fileName;
        [config, ~, state, result] = run(config, loadOptions);
        cases{end+1} = radiationCase(config,state,result);
    else
        [config, ~, state, result] = run(config, options);
        cases{end+1} = radiationCase(config,state,result);
        if options.write
            mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config,options), ...
                createDirectory=true, overwrite=logical(overrideRef));
        end
    end
    plt.style = 'line';
    plt.legend{end+1} = 'REF';
    switch state.NXDims
        case 2
            if options.plot, plt = plotDensitySlice1d(config, state, plt); end
            if options.plot, plt = plotDensity2d(config, state, plt); end
            plt.figIdx = plt.figIdx + 1;
            plt.colorIdx = plt.colorIdx + 1;
    end
end

%< Numeric
if enableNum
    config.cfl=options.cfl;
    config.dt=options.dt;
    config.nx=axisCounts(options.resolution,config.nDims);
    order = study.Orders;
    % nuv = [0, 19;6,8;10, 0]; % same DoFs
    % nuv = [0, 33;2,30;8,18;17, 0;8, 0;0, 18]; % same DoFs
    % nuv = [6, 0; 6, 4;6, 16];
    % nuv = [1, 8;8, 8;16, 8];
    nuv = study.VelocityPairs;
    for k = 1:size(nuv, 1)
        config.nu = nuv(k, 1);
        config.nv = nuv(k, 2:end);
        config.ckptPostfix = sprintf('epsilon%.0e_nu%d_nv%d', ...
            config.epsilon, config.nu, config.nv);
        for j = 1:length(order)
            switch order(j)
                case 1
                    config.tOdeIntName = 'be';
                    config.xBasisOrder = 1;
                case 2
                    config.tOdeIntName = 'sdirk3';
                    config.xBasisOrder = 2;
                case 3
                    config.tOdeIntName = 'sdirk3';
                    config.xBasisOrder = 3;
            end
            if options.integrator~="auto",config.tOdeIntName=char(options.integrator);end
            config.ckptPrefix = [upper(config.schemeName), num2str(config.xBasisOrder)];
            switch config.id
                case 'ex04_2dt'
                    config.ckptPrefix = strjoin({'BM2DT', config.ckptPrefix}, '_');
            end

            if ~isempty(plt.time) && ~overrideNum
                timeStr = sprintf('t%.17g', plt.time);
                timeStr = strrep(timeStr, '.', 'p');
                fileName = sprintf('%s_state_%s_%s.mat', ...
                    config.ckptPrefix, config.ckptPostfix, timeStr);
            else
                fileName = sprintf('%s_state_%s.mat', ...
                    config.ckptPrefix, config.ckptPostfix);
            end
            fileName = fullfile(config.ckptDir, fileName);

            if options.write && exist(fileName, 'file') && ~overrideNum
                loadOptions = options;
        loadOptions.loadFile = fileName;
        [config, ~, state, result] = run(config, loadOptions);
        cases{end+1} = radiationCase(config,state,result);
            else
                [config, ~, state, result] = run(config, options);
                cases{end+1} = radiationCase(config,state,result);
                if options.write
                    mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config,options), ...
                createDirectory=true, overwrite=logical(overrideNum));
                end
            end

            plt.style = 'scatter';
            plt.legend{end+1} = sprintf('MMDG%d', order(j));
            switch state.NXDims
                case 2
                    if options.plot, plt = plotDensitySlice1d(config, state, plt); end
                    if options.plot, plt = plotDensity2d(config, state, plt); end
            end
            plt.figIdx = plt.figIdx + 1;
            plt.colorIdx = plt.colorIdx + 1;
            plt.markerIdx = plt.markerIdx + 1;
        end
    end
end
%% SIMULATION


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

result = radiationResult("beamRadiationExample",options,state,result,cases);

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

config.scattering = fScattering(config);
config.ic = fInit(config);

if ~isempty(options.absorption),config.absorption=options.absorption;end
if ~isempty(options.source),config.source=options.source;end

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
        config.nu, reduction=config.vDimReduction);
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

function h = fSource(config)
h = @(x, v, t) fSourceImpl(x, v, t, config);
end

function f = fSourceImpl(x, v, ~, ~)
v0 = [sqrt(3)/2; 1/2];
kappa = 100;
sigma = sqrt(1e-2);
nd = size(x, 1);
x0 = zeros(nd, 1);
Gx = exp(-sum((x - x0).^2, 1) / (2 * sigma^2)) / (sqrt(2*pi)*sigma)^nd;
Gv = exp(kappa * v0.' * v) / (2*pi*besseli(0, kappa));
f = Gx .* Gv;
end

function h = fScattering(config)
h = @(x) fScatteringImpl(x, config);
end

function C = fScatteringImpl(x, ~)
C = double(x(1, :) > 0.5) * 10;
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
xline(ax, 0.5, '--w', 'LineWidth', 3, 'HandleVisibility', 'off');
% if ~isempty(plt.time)
%     t = plt.time;
% else
%     t = config.tFinal;
% end
% ti = title(sprintf('t = %.2f', t));
% set(ti, 'FontSize', plt.styleOptions.TitleFontSize);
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

function plt = plotDensitySlice1d(config, state, plt)

[~, plt.Figures] = mdemat.utils.visual.namedFigure(plt.Figures, sprintf('window_%d', 1));
ax = gca;
hold(ax, 'on');
bounds=reshape(config.xBBox,2,[]);
r=linspace(max(bounds(1,:)),min(bounds(2,:)),256);
s=radiationDensityAtPoints(state,[r*sqrt(3)/2;r/2]);

styleOptions = mdemat.utils.visual.plotStyle();
if strcmpi(plt.style, 'line')
    style = namedargs2cell(mdemat.utils.visual.curveStyle(styleOptions, ...
        plt.colorIdx, plt.markerIdx, kind="line"));
else
    style = namedargs2cell(mdemat.utils.visual.curveStyle(styleOptions, ...
        plt.colorIdx, plt.markerIdx, kind="scatter"));
end
if contains(plt.legend{end}, 'REF')
    label = sprintf('%s', plt.legend{end});
else
    if config.nu == 0
        label = sprintf('S_{%d}', config.nv);
    elseif config.nv == 0
        label = sprintf('P_{%d}', config.nu-1);
    else
        label = sprintf('P_{%d}S_{%d}', config.nu-1, config.nv);
    end
end
plot(ax, r, s, style{:}, 'DisplayName', label);
xline(ax, 0.5, '--r', 'LineWidth', 3, 'HandleVisibility', 'off');
legend(ax, 'show', 'FontSize', styleOptions.LegendFontSize, ...
    'Location', styleOptions.LegendLocation);
xlim([-config.L, config.L]);
xticks(-config.L:0.25:config.L);
ylim([-0.05, 5.05]);
xl = xlabel(ax, 'x');
yl = ylabel(ax, '\rho');
set(ax, 'FontSize', styleOptions.FontSize);
set(xl, 'FontSize', styleOptions.AxisLabelFontSize);
set(yl, 'FontSize', styleOptions.AxisLabelFontSize);
if ~isempty(plt.time)
    t = plt.time;
else
    t = config.tFinal;
end
ti = title(sprintf('t = %.2f', t));
set(ti, 'FontSize', plt.styleOptions.TitleFontSize);
if ~isempty(plt.time)
    timeStr = sprintf('t%.17g', plt.time);
    timeStr = strrep(timeStr, '.', 'p');
    fileName = sprintf('%s_slice_%s_%s.pdf', config.ckptPrefix, plt.slicePostfix, timeStr);
else
    fileName = sprintf('%s_slice_%s.pdf', config.ckptPrefix, plt.slicePostfix);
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
