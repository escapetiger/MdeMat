function output = plasmaCollisionExample(options)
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
    options.epsilon (1,1) double {mustBeReal,mustBeFinite,mustBePositive,mustBeNonempty}
    options.modelVariant (1,1) string {mustBeMember(options.modelVariant,["ex03ldh","ex03ldi","ex03tsh","ex03tsi"])}
    options.tau0Levels (1,:) double {mustBeReal,mustBeNonempty}
    options.alpha1 (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.alpha2 (1,1) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.resolution (1,:) double {mustBeInteger,mustBePositive,mustBeFinite,mustBeNonempty}
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
callerPath=path;examplePath=onCleanup(@()path(callerPath)); %#ok<NASGU> Scoped shared example helpers.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% Keep the model/study configuration contract local to this research case.
options = plasmaOptions(options,optionInfo);
options.beforeFigures = [];
if options.plot,options.beforeFigures=findall(groot,'Type','figure');end
study=struct('Tau0Levels',options.tau0Levels);
state = []; result = [];

%==========================================================================
% FileName: plasmaCollisionExample
% Author: Yi CAI
% Date: 27/01/2026
% Description:
%   Collision comparison.
%==========================================================================


%% EXECUTION
% Common configuration file
config = plasmaConfig(options);
config.schemeName = 'apdghs'; % This study explicitly constructs ApDghsScheme.

% Checkpoint information
config.id = char(options.modelVariant);
config.ckptDir = mdemat.utils.environment.outputDirectory('plasma_plasmaCollisionExample', options.outputDirectory);
config.ckptPrefix = [upper(config.schemeName), num2str(config.xBasisOrder)];
if config.useFilter
    config.ckptPrefix = ['F', config.ckptPrefix];
end
switch config.id
    case 'ex03ldh'
        config.ckptPrefix = strjoin({'LDH', config.ckptPrefix}, '_');
        config.tFinal = options.finalTime;
        config.ckptTimeStamps = options.checkpointTimes;
    case 'ex03ldi'
        config.ckptPrefix = strjoin({'LDI', config.ckptPrefix}, '_');
        config.tFinal = options.finalTime;
        config.ckptTimeStamps = options.checkpointTimes;
        % config.tFinal = 400;
        % config.ckptTimeStamps = [];
    case 'ex03tsh'
        config.ckptPrefix = strjoin({'TSH', config.ckptPrefix}, '_');
        config.tFinal = options.finalTime;
        config.ckptTimeStamps = options.checkpointTimes;
    case 'ex03tsi'
        config.ckptPrefix = strjoin({'TSI', config.ckptPrefix}, '_');
        config.tFinal = options.finalTime;
        config.ckptTimeStamps = options.checkpointTimes;
end
config.epsilon = options.epsilon(1);
config.vBBox = options.velocityBounds;
config.ckptFigureName = 'f';
config.verbose = options.verbosity;


ownedFigures = struct();
if options.write && ~options.overwrite && isfolder(config.ckptDir) && ...
        ~isempty(dir(fullfile(config.ckptDir, '*.pdf')))
    error('mdemat:execution:OutputExists', 'Choose an empty run directory or enable Overwrite.');
end
override = options.overwrite;
lineStyleOptions = mdemat.utils.visual.plotStyle();
fieldStyleOptions = mdemat.utils.visual.plotStyle();
tau0Level = study.Tau0Levels;
tau0 = 10.^tau0Level;


kmax = length(tau0);
runData = cell(1,kmax);
for k = 1:kmax
    config.tau0 = tau0(k);
    config.ckptPostfix = sprintf('tau0%.0e', tau0(k));
    % fileName = sprintf('%s_state_%s.mat', config.ckptPrefix, config.ckptPostfix);
    tckpt = config.tFinal;
    timeToken=strrep(sprintf('%.17g',tckpt),'.','p');
    fileName = sprintf('%s_state_%s_t%s.mat', config.ckptPrefix, config.ckptPostfix, timeToken);
    fileName = fullfile(config.ckptDir, fileName);

    if options.write && exist(fileName, 'file') && ~override
        loadOptions = options;
        loadOptions.loadFile = fileName;
        [config, ~, state, result] = run(config, loadOptions);
    else
        [config, ~, state, result] = run(config, options);
        if options.write
            mdemat.custom.execution.saveStudyState(fileName, state, identity=studyIdentity(config, options), ...
                createDirectory=true, overwrite=logical(override));
        end
    end

    runData{k} = result;

    if options.plot
        % Save distribution plot
        [~, ownedFigures] = mdemat.utils.visual.namedFigure(ownedFigures, 'window_2');
        ax = gca;
        xRef = mean(state.XDisc.Element.Geometry.Vertices,2);
        V = linspace(config.vBBox(1), config.vBBox(2), 512);
        X = zeros(1,state.XDisc.NMeshElements);
        for cellId = 1:state.XDisc.NMeshElements
            geometry = state.XDisc.cellGeometry(cellId);
            X(cellId) = geometry.Origin+geometry.Jacobian*xRef;
        end
        F = state.distribution(xRef, V);
        if config.verbose == 2
            surface(ax,X,V,zeros(numel(V),numel(X)),F.', ...
                'FaceColor','interp','EdgeColor','none');
        else
            FInf = state.equilibrium(xRef, V);
            surface(ax,X,V,zeros(numel(V),numel(X)),(F-FInf).', ...
                'FaceColor','interp','EdgeColor','none');
        end
        axis(ax, 'xy', 'equal', 'tight');
        xl = xlabel(ax, 'x');
        yl = ylabel(ax, 'v');
        set(ax, 'FontSize', fieldStyleOptions.FontSize);
        set(xl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        set(yl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        colormap(ax, fieldStyleOptions.ColorMap);
        colorbar(ax);
        ti = title(sprintf('t = %.8g', state.History.time(end)));
        set(ti, 'FontSize', fieldStyleOptions.TitleFontSize);
        clim(ax, [-0.05, 0.65]);
        % fileName = sprintf('%s_f_%s_t%dp0.pdf', config.ckptPrefix, config.ckptPostfix, tckpt);
        fileName = sprintf('%s_f_%s.pdf', config.ckptPrefix, config.ckptPostfix);
        fileName = fullfile(config.ckptDir, fileName);
        if options.write, exportgraphics(ax, fileName, 'ContentType', 'vector'); end

        % % Save free energy plot
        % figure(3);
        % ax = gca;
        % hold(ax, 'on');
        % t = state.History.time;
        % potentialEnergy = sqrt(2*state.History.potentialEnergy);
        % freeEnergy = max(1e-35, potentialEnergy);
        % if k <= k0
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k, kind="line"));
        % else
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k-k0, kind="scatter"));
        % end
        % line = plot(t, freeEnergy, style{:});
        % set(line, 'LineWidth', 3, 'MarkerSize', 8);
        % peLegs{k} = sprintf('$\\tau_0=10^{%d}$', tau0Level(k));
        % leg = legend(ax, peLegs(1:k));
        % set(leg, 'Location', lineStyleOptions.LegendLocation);
        % set(leg, 'FontSize', lineStyleOptions.LegendFontSize);
        % set(leg, 'Interpreter', 'latex');
        % set(ax, 'YScale', 'log');
        % hold(ax, 'off');
        % xlim([0, config.tFinal]);
        % xl = xlabel('t');
        % ax.XAxis.Exponent = 0;
        % ax.XAxis.TickLabelFormat = '%.0f';
        % ylim([5e-8, 5e2]);
        % yticks(logspace(-18, 2, 21));
        % yticklabels(arrayfun(@(x) sprintf('%.0e', x), logspace(-18, 2, 21), 'Un', 0));
        % set(ax, 'FontSize', fieldStyleOptions.FontSize);
        % set(xl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        % ti = title('Potential energy');
        % set(ti, 'FontSize', fieldStyleOptions.TitleFontSize);
        % fileName = sprintf('%s_potential_energy.pdf', config.ckptPrefix);
        % fileName = fullfile(config.ckptDir, fileName);
        % exportgraphics(ax, fileName, 'ContentType', 'vector');
        %
        % % Save relative entropy plot
        % figure(4);
        % ax = gca;
        % hold(ax, 'on');
        % t = state.History.time;
        % L2FDistance = max(1e-35, state.History.L2FDistance);
        % if k <= k0
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k, kind="line"));
        % else
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k-k0, kind="scatter"));
        % end
        % line = plot(t, L2FDistance, style{:});
        % set(line, 'LineWidth', 3, 'MarkerSize', 8);
        % peLegs{k} = sprintf('$\\tau_0=10^{%d}$', tau0Level(k));
        % leg = legend(ax, peLegs(1:k));
        % set(leg, 'Location', lineStyleOptions.LegendLocation);
        % set(leg, 'FontSize', lineStyleOptions.LegendFontSize);
        % set(leg, 'Interpreter', 'latex');
        % set(ax, 'YScale', 'log');
        % hold(ax, 'off');
        % xlim([0, config.tFinal]);
        % xl = xlabel('t');
        % ax.XAxis.Exponent = 0;
        % ax.XAxis.TickLabelFormat = '%.0f';
        % ylim([5e-5, 5e2]);
        % yticks(logspace(-16, 4, 21));
        % yticklabels(arrayfun(@(x) sprintf('%.0e', x), logspace(-16, 4, 21), 'Un', 0));
        % set(ax, 'FontSize', fieldStyleOptions.FontSize);
        % set(xl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        % % ti = title('$\|f-f_\infty\|_{L^2(f_\infty^{-1})}$');
        % % set(ti, 'Interpreter','latex', 'FontSize', 16);
        % ti = title('Distance to kinetic equilibrium');
        % set(ti, 'FontSize', fieldStyleOptions.TitleFontSize);
        % fileName = sprintf('%s_relative_entropy.pdf', config.ckptPrefix);
        % fileName = fullfile(config.ckptDir, fileName);
        % exportgraphics(ax, fileName, 'ContentType', 'vector');
        %
        % % Save trend to macro equilibrium plot
        % figure(5);
        % ax = gca;
        % hold(ax, 'on');
        % t = state.History.time;
        % L2RhoDistance = max(1e-35, state.History.L2RhoDistance);
        % if k <= k0
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k, kind="line"));
        % else
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k-k0, kind="scatter"));
        % end
        % line = plot(t, L2RhoDistance, style{:});
        % set(line, 'LineWidth', 3, 'MarkerSize', 8);
        % peLegs{k} = sprintf('$\\tau_0=10^{%d}$', tau0Level(k));
        % leg = legend(ax, peLegs(1:k));
        % set(leg, 'Location', lineStyleOptions.LegendLocation);
        % set(leg, 'FontSize', lineStyleOptions.LegendFontSize);
        % set(leg, 'Interpreter', 'latex');
        % set(ax, 'YScale', 'log');
        % hold(ax, 'off');
        % xlim([0, config.tFinal]);
        % xl = xlabel('t');
        % ax.XAxis.Exponent = 0;
        % ax.XAxis.TickLabelFormat = '%.0f';
        % ylim([5e-8, 5e2]);
        % yticks(logspace(-16, 4, 21));
        % yticklabels(arrayfun(@(x) sprintf('%.0e', x), logspace(-16, 4, 21), 'Un', 0));
        % set(ax, 'FontSize', fieldStyleOptions.FontSize);
        % set(xl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        % ti = title('Distance to macroscopic equilibrium');
        % set(ti, 'FontSize', fieldStyleOptions.TitleFontSize);
        % fileName = sprintf('%s_macro_relative_entropy.pdf', config.ckptPrefix);
        % fileName = fullfile(config.ckptDir, fileName);
        % exportgraphics(ax, fileName, 'ContentType', 'vector');
        %
        % % Save trend to local equilibrium plot
        % figure(6);
        % ax = gca;
        % hold(ax, 'on');
        % t = state.History.time;
        % L2Entropy = max(1e-35, state.History.L2Entropy);
        % if k <= k0
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k, kind="line"));
        % else
        %     style = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, k+1, k-k0, kind="scatter"));
        % end
        % line = plot(t, L2Entropy, style{:});
        % set(line, 'LineWidth', 3, 'MarkerSize', 8);
        % peLegs{k} = sprintf('$\\tau_0=10^{%d}$', tau0Level(k));
        % leg = legend(ax, peLegs(1:k));
        % set(leg, 'Location', lineStyleOptions.LegendLocation);
        % set(leg, 'FontSize', lineStyleOptions.LegendFontSize);
        % set(leg, 'Interpreter', 'latex');
        % set(ax, 'YScale', 'log');
        % hold(ax, 'off');
        % xlim([0, config.tFinal]);
        % xl = xlabel('t');
        % ax.XAxis.Exponent = 0;
        % ax.XAxis.TickLabelFormat = '%.0f';
        % ylim([5e-5, 5e2]);
        % yticks(logspace(-16, 4, 21));
        % yticklabels(arrayfun(@(x) sprintf('%.0e', x), logspace(-16, 4, 21), 'Un', 0));
        % set(ax, 'FontSize', fieldStyleOptions.FontSize);
        % set(xl, 'FontSize', fieldStyleOptions.AxisLabelFontSize);
        % ti = title('Distance to local equilibrium');
        % set(ti, 'FontSize', fieldStyleOptions.TitleFontSize);
        % fileName = sprintf('%s_micro_relative_entropy.pdf', config.ckptPrefix);
        % fileName = fullfile(config.ckptDir, fileName);
        % exportgraphics(ax, fileName, 'ContentType', 'vector');
    end


    if options.plot
        % Save conservation plot
        [~, ownedFigures] = mdemat.utils.visual.namedFigure(ownedFigures, 'window_8');
        ax = gca;
        hold(ax, 'on');
        style1 = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, 1, 1, kind="line"));
        style2 = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, 2, 2, kind="line"));
        style3 = namedargs2cell(mdemat.utils.visual.curveStyle(lineStyleOptions, 3, 3, kind="line"));
        t = state.History.time;
        mass = state.History.mass;
        momentum = state.History.momentum;
        totalEnergy = state.History.totalEnergy;
        mass = mass - mass(1);
        momentum = momentum - momentum(1);
        totalEnergy = totalEnergy - totalEnergy(1);
        line = plot(t, mass, style1{:});
        set(line, 'LineWidth', 2);
        line = plot(t, momentum, style2{:});
        set(line, 'LineWidth', 2);
        line = plot(t, totalEnergy, style3{:});
        set(line, 'LineWidth', 2);
        distLegs = cell(1, 3);
        distLegs{1} = 'mass';
        distLegs{2} = 'momentum';
        distLegs{3} = 'total energy';
        leg = legend(ax, distLegs);
        set(leg, 'Location', lineStyleOptions.LegendLocation);
        set(leg, 'FontSize', lineStyleOptions.LegendFontSize);
        set(leg, 'Interpreter', 'latex');
        xlim([0, config.tFinal]);
        xl = xlabel('$t$');
        set(xl, 'Interpreter', 'latex');
        ylim([-1e-5, 1e-5]);
        yticks(-1e-5:5e-6:1e-5);
        yticklabels(arrayfun(@(x) sprintf('%.0e', x), -1e-5:5e-6:1e-5, 'Un', 0));
        title('Conservation');
        fileName = sprintf('%s_conservation.pdf', config.ckptPrefix);
        fileName = fullfile(config.ckptDir, fileName);
        if options.write, exportgraphics(ax, fileName, 'ContentType', 'vector'); end
    end
end

%% SIMULATION


if isempty(result) && ~isempty(state)
    result = struct('schemaVersion', 1, 'completed', true, 'diagnostics', state.History);
end

result.Runs = runData;
result.Parameters = struct('tau0',tau0);
output = plasmaStudyResult("plasmaCollisionExample",options,state,result);

end

function [config, scheme, state, result] = run(config, options)
plotSchedule=mdemat.application.experiment.observationPlan(options);

config.nDims = 1; % Dimension
switch config.id
    case 'ex03ldh'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [0, config.L]; % Spatial bounding box
        config.delta = options.amplitude; % Perturbation
    case 'ex03ldi'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [-config.L, config.L]; % Spatial bounding box
        config.delta = options.amplitude; % Perturbation
    case 'ex03tsh'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [0, config.L]; % Spatial bounding box
        config.delta = options.amplitude; % Perturbation
        config.alpha1 = options.alpha1;
        config.alpha2 = options.alpha2;
    case 'ex03tsi'
        config.L = options.domainLength; % Length of domain
        config.kappa = plasmaWaveNumber(config,options); % Wave length
        config.xBBox = [-config.L, config.L]; % Spatial bounding box
        config.T0 = options.temperature; % Temperature parameter
        config.delta = options.amplitude; % Perturbation
        config.alpha1 = options.alpha1;
        config.alpha2 = options.alpha2;
end
config.T0 = options.temperature; % Temperature parameter
config.nx = options.resolution; % Grid resolution
config.nh = options.modes; % Number of Hermite modes - 1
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
scheme.setObservation('plot', plotOptions);


vElement = mdemat.common.spm.hermiteSpace(1, config.nh, temperature= config.T0);
vDisc = vElement;

xDisc = plasmaSpatialSpace(config,options);
state = mdemat.application.plasma.ApHermiteState(xDisc, vDisc);
if isfield(options, 'loadFile')
    prototype = scheme.initialize(state);
    [state, provenance] = mdemat.custom.execution.loadStudyState(options.loadFile, prototype, ...
        identity=studyIdentity(config, options), expectedTime=config.tFinal);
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

function h = DInit(config)
h = @(x, varargin) DInitImpl(config, x, varargin{:});
end

function D = DInitImpl(config, x, varargin)
if isempty(varargin), nh = config.nh; else, nh = varargin{1}; end

kappa = config.kappa;
delta = config.delta;
rhoInf = rhoInfImpl(config, x);
switch config.id
    case {'ex03ldh', 'ex03ldi'}
        D0 = (rhoInf + delta * cos(kappa*x)) ./ sqrt(rhoInf);
        D = [D0; zeros(nh-1, size(x, 2))];
    case 'ex03tsh'
        alpha1 = config.alpha1;
        alpha2 = config.alpha2;
        tmp = (cos(2*kappa*x) + cos(3*kappa*x)) * alpha2 + cos(kappa*x);
        D0 = (alpha1 + alpha2) * (1 + delta * tmp) ;
        D2 = sqrt(2) * alpha2 * (1 + delta * tmp);
        if nh > 2
            D = [D0; zeros(1, size(x, 2)); D2; zeros(nh-3, size(x, 2))];
        else
            error('nh must be larger than 2.');
        end
    case 'ex03tsi'
        alpha1 = config.alpha1;
        alpha2 = config.alpha2;
        tmp = cos(kappa*x);
        D0 = (alpha1 + alpha2) * (1 + delta * tmp) ./ sqrt(rhoInf);
        D2 = sqrt(2) * alpha2 * (1 + delta * tmp) ./ sqrt(rhoInf);
        if nh > 2
            D = [D0; zeros(1, size(x, 2)); D2; zeros(nh-3, size(x, 2))];
        else
            error('nh must be larger than 2.');
        end
end
end

function h = phiInf(config)
h = @(x) phiInfImpl(config, x);
end

function phi = phiInfImpl(config, x)
switch config.id
    case {'ex03ldh', 'ex03tsh'}
        phi = zeros(1, size(x, 2));
    case 'ex03ldi'
        kappa = config.kappa;
        phi = 0.2*sin(kappa*x);
    case 'ex03tsi'
        kappa = config.kappa;
        phi = 0.1*(1-cos(kappa*x));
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
