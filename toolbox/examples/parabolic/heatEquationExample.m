function result = heatEquationExample(options)
%% heatEquationExample.m
% Solve the 1D heat equation using method of lines with multiple integrator types
%
% Problem: ∂u/∂t = α ∂²u/∂x², x ∈ [0,1], t > 0
% Boundary conditions: u(0,t) = u(1,t) = 0
% Initial condition: u(x,0) = sin(πx)
% Exact solution: u(x,t) = exp(-π²αt) sin(πx)
%
% Tests explicit, implicit, and IMEX integrators for parabolic PDEs.

arguments
    options.diffusivity (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.meshType (1,1) string {mustBeMember(options.meshType,["structured","unstructured"])}
    options.meshSeed (1,1) double {mustBeInteger,mustBeNonnegative,mustBeFinite}
    options.methods (1,:) string {mustBeMember(options.methods,[ ...
        "Be","Bdf2","Bdf3","Sdirk2","Fe", ...
        "Heun","Exrk4","Ssprk3","Ars111","Ars222", ...
        "Ars443"])}
    options.plot (1, 1) logical
    options.verbose (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.interiorPoints (1,1) double {mustBeReal,mustBeFinite,mustBeInteger,mustBeGreaterThanOrEqual(options.interiorPoints,3)}
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.implicitStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.explicitStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.imexStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
originalFigure=get(groot,'CurrentFigure');
originalFigures=findall(groot,'Type','figure');
figureGuard=onCleanup(@() restoreCurrentFigure(originalFigure));
printLine = @(varargin) printMessage(options.verbose, varargin{:});
runtimeSettings=options.runtime;
if isstruct(runtimeSettings)
    if ~isfield(runtimeSettings,'Level'),runtimeSettings.Level=double(options.verbose);end
    runtimeSettings=mdemat.utils.analyze.progressSettings(runtimeSettings);
end
studyClock = tic;
% An empty outputDirectory disables export; verbose=false suppresses reports.
% Tables, exact scientific metadata and segment reports are returned in result.

%% Problem Setup
alpha = options.diffusivity;             % Thermal diffusivity
n = options.interiorPoints;
mesh=mdemat.common.geometry.boxMesh([0,1],n+1,type=options.meshType,seed=options.meshSeed);
if options.meshType=="structured"
    coordinates=mesh.Vertices{1}(:);
else
    coordinates=sort(mesh.Vertices(:));
end
x=coordinates(2:end-1);
weights=(coordinates(3:end)-coordinates(1:end-2))/2;
dx=min(diff(coordinates)); % conservative scale for explicit stability

final_time = options.finalTime;

% Initial condition
u0 = sin(pi * x);

% Spatial discretization using finite differences
e = ones(n, 1);
if options.meshType=="structured"
    L=alpha/dx^2*spdiags([e,-2*e,e],-1:1,n,n);
else
    spatial=mdemat.common.fdm.GeneralizedLaplacianOperator(mesh);
    plan=spatial.Plan;coordinates=plan.Points(:);
    [coordinates,permutation]=sort(coordinates);
    fullMatrix=spatial.matrix();fullMatrix=fullMatrix(permutation,permutation);
    x=coordinates(2:end-1);u0=sin(pi*x);
    L=alpha*fullMatrix(2:end-1,2:end-1);
end

% For IMEX methods: split the diffusion operator
% (Here we use implicit treatment for the entire operator)
F = [];                  % No nonlinear term
S = [];                  % No source term

% Exact solution for comparison
exact_solution = @(t) exp(-pi^2 * alpha * t) * sin(pi * x);
mdematstudy.referenceSource(@(X,t)exp(-pi^2*alpha*t).*sin(pi*X(1,:)), ...
    fields="Values",label="连续精确解",style=struct('Color',[0,0,0],'LineStyle','-','Marker','none','LineWidth',3));

%% Setup integrators
% Different time step sizes based on stability requirements
dt_implicit = options.implicitStep;     % Larger step for implicit methods
dt_explicit = options.explicitStep;    % Much smaller for explicit (CFL condition)
dt_imex = options.imexStep;         % Similar to implicit for IMEX


% Forward Euler spectral stability: |1+dt*lambda_j|<=1. This is
% evaluated for the actual selected operator, not inferred from nominal h.
% For nonnormal matrices it does not bound transient amplification.
eigenvalues=eig(full(L));spectralTolerance=128*eps*max(1,norm(L,Inf));
active=abs(eigenvalues)>spectralTolerance;
assert(all(real(eigenvalues(active))<0), ...
    'mdemat:examples:HeatSpatialSpectrum', ...
    'The selected heat discretization needs a dissipative spectrum for this explicit comparison.');
dt_cfl=min(-2*real(eigenvalues(active))./abs(eigenvalues(active)).^2);
printLine('Forward Euler spectral stability bound: dt <= %.6f\n',dt_cfl);
if dt_explicit > dt_cfl
    printLine('Warning: Explicit time step (%.6f) exceeds CFL limit!\n', dt_explicit);
    dt_explicit = 0.8 * dt_cfl;  % Use 80% of CFL limit for safety
    printLine('Adjusted explicit time step to: %.6f\n', dt_explicit);
end

% Create integrators
implicit_integrators = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.Bdf2Integrator(final_time)
    mdemat.common.dae.structured.Bdf3Integrator(final_time)
    mdemat.common.dae.structured.Sdirk2Integrator(final_time)
};

explicit_integrators = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.HeunIntegrator(final_time)
    mdemat.common.dae.structured.Exrk4Integrator(final_time)
    mdemat.common.dae.structured.Ssprk3Integrator(final_time)
};

imex_integrators = {
    mdemat.common.dae.structured.Ars111Integrator(final_time)
    mdemat.common.dae.structured.Ars222Integrator(final_time)
    mdemat.common.dae.structured.Ars443Integrator(final_time)
};

% Combine all integrators
all_integrators = [implicit_integrators; explicit_integrators; imex_integrators];
n_methods = length(all_integrators);

% Extract integrator names and types
integrator_names = cell(n_methods, 1);
integrator_types = cell(n_methods, 1);

for i = 1:n_methods
    class_name = class(all_integrators{i});
    name_parts = strsplit(class_name, '.');
    base_name = name_parts{end};
    integrator_names{i} = strrep(base_name, 'Integrator', '');

    % Determine type
    if i <= length(implicit_integrators)
        integrator_types{i} = 'Implicit';
    elseif i <= length(implicit_integrators) + length(explicit_integrators)
        integrator_types{i} = 'Explicit';
    else
        integrator_types{i} = 'IMEX';
    end
end

if ~isempty(options.methods)
    unknown=setdiff(options.methods,string(integrator_names));
    if ~isempty(unknown),error('mdemat:example:OdeMethod','Unknown method: %s.',join(unknown,', '));end
    keep=ismember(string(integrator_names),options.methods);
    all_integrators=all_integrators(keep);integrator_names=integrator_names(keep);
    integrator_types=integrator_types(keep);n_methods=numel(all_integrators);
end
control=mdemat.common.execution.currentControl();
if ~isempty(control),control.requestCases(n_methods);end
live=[];
if options.plot
    graph=mesh.graphify();if isa(graph,'mdemat.data.mesh.SeparableGraph'),graph=graph.full();end
    meshView=struct('Coordinates',graph.Vertices.','Edges',graph.Edges);
    live=mdematstudy.LiveField(true,@(value)heatSamples(coordinates,meshView,value),"heat_methods",1,final_time, ...
        plotTimes=plotSchedule.RequestedTimes,reference=@(X,t)exp(-pi^2*alpha*t).*sin(pi*X(1,:)),referenceLineWidth=3);
end

%% Solve with all integrators
printLine('\nSolving 1D heat equation with multiple integrator types...\n');
printLine('Grid points: %d, dx = %.4f\n', n, dx);
printLine('Implicit methods dt: %.5f\n', dt_implicit);
printLine('Explicit methods dt: %.5f\n', dt_explicit);
printLine('IMEX methods dt: %.5f\n\n', dt_imex);

% Storage for solutions at final time
U_solutions = zeros(n_methods, n);
computational_costs = zeros(n_methods, 1);
runtimeReports = cell(n_methods, 1);

for i = 1:n_methods
    printLine('Solving with %s (%s)...\n', integrator_names{i}, integrator_types{i});

    integrator = all_integrators{i};

    % Choose appropriate time step based on method type
    if strcmp(integrator_types{i}, 'Explicit')
        dt = dt_explicit;
    elseif strcmp(integrator_types{i}, 'IMEX')
        dt = dt_imex;
    else
        dt = dt_implicit;
    end

    n_steps = ceil(final_time / dt);

    % Initialize solution history
    integrator.update(u0);

    % Time stepping
    U_current = u0;
    tracker = mdemat.custom.execution.runtimeReport(runtimeSettings, ...
        initialTime=0, finalTime=final_time, scheme=string(mfilename), integrator=class(integrator));
    tracker.phase('Integration', true);
    loopClock = tic;
    try
        for k = 1:n_steps
            integrator.setTimeStep(dt=dt);

            % Call appropriate step method based on integrator type
            if strcmp(integrator_types{i}, 'Implicit')
                U_new = integrator.step(L=L, S=S, M=[]);
            elseif strcmp(integrator_types{i}, 'Explicit')
                % For explicit methods, treat diffusion as nonlinear operator
                U_new = integrator.step(L=[], F=@(u) L*u, S=[], M=[]);
            else % IMEX
                % For IMEX methods, treat diffusion implicitly
                U_new = integrator.step(L=L, F=F, S=S, M=[]);
            end

            integrator.update(U_new);
            integrator.advance();
            tracker.accepted(k, integrator.Time.Now);
            U_current = U_new;
            value=struct('U',U_new,'Values',U_new,'Time',integrator.Time.Now, ...
                'Coordinates',x,'Grid',mesh,'Method',string(integrator_names{i}), ...
                'Representation','Interior nodal values; zero Dirichlet endpoints');
            if ~isempty(live),live.update(struct('Kind','accepted'),value);end
            mdematstudy.odeBoundary(integrator_names{i},integrator.Time.Now,k,value,struct('Dt',dt));

        end
    catch failure
        if strcmp(failure.identifier,'mdemat:execution:Stopped'),tracker.finish('PARTIAL');
        else,tracker.finish('FAILED', failure.identifier, failure.message);end
        rethrow(failure);
    end
    runtimeReports{i} = tracker.finish('COMPLETED');
    computational_time = toc(loopClock);

    % Store final solution and computational cost
    U_solutions(i, :) = U_current.';
    computational_costs(i) = computational_time;
    if ~isempty(control)
        Method=string(integrator_names(1:i));Time=final_time*ones(i,1);Seconds=computational_costs(1:i);
        control.publishTables(struct('CompletedMethods',table(Method,Time,Seconds)));
        control.completedCase(struct('Kind','case','Index',i,'Time',final_time,'Method',string(integrator_names{i})),value,runtimeReports{i});
        control.throwIfStopped();
    end

    printLine('  Completed in %.3f seconds (%d steps)\n', computational_time, n_steps);
end

if ~isempty(live),live.close();end

%% Compute exact solution at final time
U_exact = exact_solution(final_time);

if options.plot
    %% Plot results

    % Define colors for different types
    colors_implicit = lines(length(implicit_integrators));
    colors_explicit = autumn(length(explicit_integrators));
    colors_imex = spring(length(imex_integrators));

    % Solution comparison at final time
    mdemat.utils.visual.createFigure(name='Heat Equation Final Solution',makeCurrent=true);
    plot(x, U_exact, 'k-', 'LineWidth', 3, 'DisplayName', 'Exact');
    hold on;

    color_idx = [1, 1, 1]; % Index for each type
    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            style = 'o';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            style = 's';
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            color = colors_imex(color_idx(3), :);
            style = '^';
            color_idx(3) = color_idx(3) + 1;
        end

        plot(x, U_solutions(i, :), style, 'Color', color, 'MarkerSize', 4, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
    end

    xlabel('x');
    ylabel('u(x,t)');
    title(sprintf('Heat Equation Solution at t = %.3f', final_time));
    legend('Location', 'northeast', 'FontSize', 8);
    grid on;

    % Error comparison
    mdemat.utils.visual.createFigure(name='Heat Equation Error Distribution',makeCurrent=true);
    color_idx = [1, 1, 1]; % Reset index
    for i = 1:n_methods
        absoluteError = abs(U_solutions(i, :)' - U_exact);

        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            style = '-';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            style = '--';
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            color = colors_imex(color_idx(3), :);
            style = '-.';
            color_idx(3) = color_idx(3) + 1;
        end

        semilogy(x, absoluteError, style, 'Color', color, 'LineWidth', 1.5, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end

    xlabel('x');
    ylabel('Absolute Error');
    title('Error Distribution');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % Solution evolution for selected methods (implicit and explicit comparison)
    mdemat.utils.visual.createFigure(name='Heat Equation Exact Evolution',makeCurrent=true);
    t_evolution = [0, final_time/4, final_time/2, final_time];
    colors_evolution = {'k-', 'b-', 'r-', 'g-'};

    for t_idx = 1:length(t_evolution)
        U_t = exact_solution(t_evolution(t_idx));
        plot(x, U_t, colors_evolution{t_idx}, 'LineWidth', 1.5, ...
            'DisplayName', sprintf('t = %.3f', t_evolution(t_idx)));
        hold on;
    end

    xlabel('x');
    ylabel('u(x,t)');
    title('Solution Evolution (Exact)');
    legend('Location', 'northeast');
    grid on;

    % Computational cost comparison
    mdemat.utils.visual.createFigure(name='Heat Equation Computational Cost',makeCurrent=true);
    color_idx = [1, 1, 1]; % Reset index
    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            marker = 'o';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            marker = 's';
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            color = colors_imex(color_idx(3), :);
            marker = '^';
            color_idx(3) = color_idx(3) + 1;
        end

        semilogy(i, computational_costs(i), marker, 'Color', color, ...
            'MarkerSize', 10, 'MarkerFaceColor', color, 'LineWidth', 1.5);
        hold on;
    end

    set(gca, 'XTick', 1:n_methods);
    set(gca, 'XTickLabel', integrator_names);
    xtickangle(45);
    ylabel('Computational Time (seconds)');
    title('Computational Cost Comparison');
    grid on;

    % Work-precision diagram
    mdemat.utils.visual.createFigure(name='Heat Equation Work-Precision',makeCurrent=true);
    max_errors = zeros(n_methods, 1);
    for i = 1:n_methods
        absoluteError = abs(U_solutions(i, :)' - U_exact);
        max_errors(i) = max(absoluteError);
    end

    color_idx = [1, 1, 1]; % Reset index
    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            marker = 'o';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            marker = 's';
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            color = colors_imex(color_idx(3), :);
            marker = '^';
            color_idx(3) = color_idx(3) + 1;
        end

        loglog(computational_costs(i), max_errors(i), marker, 'Color', color, ...
            'MarkerSize', 8, 'MarkerFaceColor', color, 'LineWidth', 1.5, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end

    xlabel('Computational Time (seconds)');
    ylabel('Maximum Error');
    title('Work-Precision Diagram');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % L2 error comparison
    mdemat.utils.visual.createFigure(name='Heat Equation L2 Error',makeCurrent=true);
    l2_errors = zeros(n_methods, 1);
    color_idx = [1, 1, 1]; % Reset index

    for i = 1:n_methods
        absoluteError = abs(U_solutions(i, :)' - U_exact);
        l2_errors(i) = sqrt(sum(weights.*absoluteError(:).^2));

        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            marker = 'o';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            marker = 's';
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            color = colors_imex(color_idx(3), :);
            marker = '^';
            color_idx(3) = color_idx(3) + 1;
        end

        semilogy(i, l2_errors(i), marker, 'Color', color, ...
            'MarkerSize', 10, 'MarkerFaceColor', color, 'LineWidth', 1.5);
        hold on;
    end

    set(gca, 'XTick', 1:n_methods);
    set(gca, 'XTickLabel', integrator_names);
    xtickangle(45);
    ylabel('L2 Error');
    title('L2 Error Comparison');
end

result = struct('schemaVersion', 1, 'names', {integrator_names}, ...
    'types', {integrator_types}, 'x', x, 'solutions', U_solutions, ...
    'finalTime', final_time, 'continuousExact', U_exact, ...
    'semiDiscreteExact', expm(full(L)*final_time)*u0, ...
    'elapsedSeconds', computational_costs);

% Keep spatial+temporal error distinct from error against the exact semidiscrete evolution.
difference = U_solutions-U_exact.';
semiDifference = U_solutions-result.semiDiscreteExact.';
continuousL2 = sqrt(abs(difference).^2*weights);
continuousMax = max(abs(difference), [], 2);
semiL2 = sqrt(abs(semiDifference).^2*weights);
steps = cellfun(@(r) r.AcceptedStep, runtimeReports);
assessmentTables = struct('WorkPrecision', table(string(integrator_names(:)), ...
    string(integrator_types(:)), continuousL2, continuousMax, semiL2, ...
    computational_costs, steps, 'VariableNames', {'Method', 'Type', ...
    'ContinuousL2Error', 'ContinuousMaxError', 'SemidiscreteL2Error', 'Seconds', 'AcceptedSteps'}));
assessmentTables.WorkPrecision.Properties.UserData = struct('Field', 'u', ...
    'Time', final_time, 'SpatialMeasure', 'physical dual-cell-weighted interior-node discrete L2', ...
    'ContinuousReference', 'exp(-pi^2*alpha*t)*sin(pi*x)', ...
    'SemidiscreteReference', 'expm(T*L)*u0 for the actual selected spatial operator', ...
    'TimingScope', 'Instrumented integration loop including progress overhead');
result.RuntimeReports = runtimeReports;
result.Tables = assessmentTables;
result.ExportManifest = struct('Status', 'DISABLED', 'Reason', 'No outputDirectory requested.');
result.ExportSeconds = 0;
beforeExport = toc(studyClock);
if strlength(options.outputDirectory)>0
    directory = mdemat.utils.environment.outputDirectory(mfilename, options.outputDirectory);
    report = struct('Schema', 'MdeMat.odeStudyReport', 'Version', 1, ...
        'Runs', {runtimeReports}, 'BeforeExportSeconds', beforeExport, ...
        'TimingScope', 'Per-segment controller stages and whole study before optional table export');
    exportClock = tic;
    result.ExportManifest = mdemat.custom.execution.writeStudyTables(directory, assessmentTables, ...
        prefix=string(mfilename), report=report, overwrite=options.overwrite);
    result.ExportSeconds = toc(exportClock);
end
result.diffusivity=alpha;
result.ResearchStudy = struct('Diffusivity',alpha,'InteriorPoints',n,'FinalTime',final_time,'ImplicitStep',dt_implicit,'ExplicitStep',dt_explicit,'ImexStep',dt_imex);

% The outer contract is identical for every example; method data remain explicit.
if options.plot
    mdematstudy.styleMethodFigures(setdiff(findall(groot,'Type','figure'),originalFigures), ...
        string(integrator_names));
end
result.StudyElapsedSeconds = toc(studyClock);
raw=result;raw.Mesh=mesh;raw.SpatialMatrix=L;raw.Weights=weights;
raw.ExplicitSpectralStepBound=dt_cfl;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","heatEquationExample",options.meshType, ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
optionInfo.Execution=struct('ExplicitStepUsed',dt_explicit,'ForwardEulerSpectralStepBound',dt_cfl);
result.Details.Options=optionInfo;
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end

function samples=heatSamples(coordinates,mesh,value)
samples=mdemat.data.sample.fieldSamples([0;value.Values;0].',axes={coordinates.'});
samples.Mesh=mesh;
end
