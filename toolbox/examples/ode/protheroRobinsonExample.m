function result = protheroRobinsonExample(options)
%% protheroRobinsonExample.m
% Solve the Prothero-Robinson equation using multiple integrator types
%
% Problem: du/dt = λ(u - φ(t)) + φ'(t)
% where φ(t) = exp(-t), λ = -100 (stiff parameter)
% Exact solution: u(t) = exp(-t) when u(0) = 1
%
% This is a standard test problem for stiff ODE solvers.
% Tests explicit, implicit, IMEX, and splitting integrators.

arguments
    options.lambda (1,1) double {mustBeReal,mustBeFinite}
    options.methods (1,:) string {mustBeMember(options.methods,[ ...
        "Bdf2","Bdf3","Imp","Sdirk2","Sdirk3", ...
        "Sdirk4","Esdirk3","Fe","Emp","Heun", ...
        "Ssprk2","Ssprk3","Exrk4","Ars111","Ars222", ...
        "Ars443","LT-ImplEx","Strang-ImplEx","LT-ExplExpl","Strang-ExplExpl"])}
    options.plot (1, 1) logical
    options.verbose (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.implicitStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.explicitStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.imexStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.splittingStep (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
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
lambda = options.lambda;           % Stiffness parameter
phi = @(t) exp(-t);      % Exact solution
phi_prime = @(t) -exp(-t);
u0 = 1;                  % Initial condition
final_time = options.finalTime;

% For IMEX methods: split into stiff linear and non-stiff parts
L = lambda;              % Stiff linear operator (implicit)
% No nonlinear term
S = @(u, t) -lambda * phi(t) + phi_prime(t);  % Source term

% For explicit methods: combine everything into one term
F_explicit = @(u, t) lambda * (u - phi(t)) + phi_prime(t);

% For splitting methods: decompose the equation
% du/dt = λu + (-λφ(t) + φ'(t))
% Split 1: du/dt = λu (stiff part - treat implicitly)
% Split 2: du/dt = -λφ(t) + φ'(t) (non-stiff source - treat explicitly)
L_split = {lambda, []};
F_split = {[], []};
S_split = {@(u, t) -lambda * phi(t), @(u, t) phi_prime(t)};
M_split = {[], []};

% Alternative splitting for demonstration:
% Split 1: du/dt = λ(u - φ(t))
% Split 2: du/dt = φ'(t)
L_split_alt = {[], []};
F_split_alt = {@(u, t) lambda * (u - phi(t)), []};
S_split_alt = {[], @(u, t) phi_prime(t)};
M_split_alt = {[], []};

% Exact solution for comparison
exact_solution = @(t) exp(-t);

%% Setup integrators
dt_implicit = options.implicitStep;      % Larger step for implicit methods
dt_imex = options.imexStep;         % Moderate step for implicit-explicit methods
dt_explicit = options.explicitStep;     % Smaller step for explicit methods (stability)
dt_splitting = options.splittingStep;    % Moderate step for splitting methods


% Create integrators with different time steps
implicit_integrators = {
%     mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.Bdf2Integrator(final_time)
    mdemat.common.dae.structured.Bdf3Integrator(final_time)
    mdemat.common.dae.structured.ImpIntegrator(final_time)
    mdemat.common.dae.structured.Sdirk2Integrator(final_time)
    mdemat.common.dae.structured.Sdirk3Integrator(final_time)
    mdemat.common.dae.structured.Sdirk4Integrator(final_time)
    mdemat.common.dae.structured.Esdirk3Integrator(final_time)
};

explicit_integrators = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.EmpIntegrator(final_time)
    mdemat.common.dae.structured.HeunIntegrator(final_time)
    mdemat.common.dae.structured.Ssprk2Integrator(final_time)
    mdemat.common.dae.structured.Ssprk3Integrator(final_time)
    mdemat.common.dae.structured.Exrk4Integrator(final_time)
};

imex_integrators = {
    mdemat.common.dae.structured.Ars111Integrator(final_time)
    mdemat.common.dae.structured.Ars222Integrator(final_time)
    mdemat.common.dae.structured.Ars443Integrator(final_time)
};

% Create splitting integrators
% Lie-Trotter splitting: implicit stiff part + explicit source
factor_integrators_lt1 = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.FeIntegrator(final_time)
};
lie_trotter_1 = mdemat.common.splitting.LieTrotterIntegrator(factors=factor_integrators_lt1);

% Strang splitting: implicit stiff part + explicit source
factor_integrators_st1 = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.FeIntegrator(final_time)
};
strang_1 = mdemat.common.splitting.StrangIntegrator(factors=factor_integrators_st1);

% Alternative Lie-Trotter: explicit nonlinear + explicit source
factor_integrators_lt2 = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.FeIntegrator(final_time)
};
lie_trotter_2 = mdemat.common.splitting.LieTrotterIntegrator(factors=factor_integrators_lt2);

% Alternative Strang: explicit nonlinear + explicit source
factor_integrators_st2 = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.FeIntegrator(final_time)
};
strang_2 = mdemat.common.splitting.StrangIntegrator(factors=factor_integrators_st2);

splitting_integrators = {
    lie_trotter_1
    strang_1
    lie_trotter_2
    strang_2
};

% Combine all integrators
all_integrators = [implicit_integrators; explicit_integrators; imex_integrators; splitting_integrators];
n_methods = length(all_integrators);

% Extract integrator names and types
integrator_names = cell(n_methods, 1);
integrator_types = cell(n_methods, 1);

for i = 1:n_methods
    if i <= length(implicit_integrators)
        class_name = class(all_integrators{i});
        name_parts = strsplit(class_name, '.');
        base_name = name_parts{end};
        integrator_names{i} = strrep(base_name, 'Integrator', '');
        integrator_types{i} = 'Implicit';
    elseif i <= length(implicit_integrators) + length(explicit_integrators)
        class_name = class(all_integrators{i});
        name_parts = strsplit(class_name, '.');
        base_name = name_parts{end};
        integrator_names{i} = strrep(base_name, 'Integrator', '');
        integrator_types{i} = 'Explicit';
    elseif i <= length(implicit_integrators) + length(explicit_integrators) + length(imex_integrators)
        class_name = class(all_integrators{i});
        name_parts = strsplit(class_name, '.');
        base_name = name_parts{end};
        integrator_names{i} = strrep(base_name, 'Integrator', '');
        integrator_types{i} = 'IMEX';
    else
        % Splitting methods
        splitting_idx = i - length(implicit_integrators) - length(explicit_integrators) - length(imex_integrators);
        switch splitting_idx
            case 1
                integrator_names{i} = 'LT-ImplEx';
                integrator_types{i} = 'Splitting';
            case 2
                integrator_names{i} = 'Strang-ImplEx';
                integrator_types{i} = 'Splitting';
            case 3
                integrator_names{i} = 'LT-ExplExpl';
                integrator_types{i} = 'Splitting';
            case 4
                integrator_names{i} = 'Strang-ExplExpl';
                integrator_types{i} = 'Splitting';
        end
    end
end

% Explicit selection preserves every concrete method's actual stage implementation.
methodIndices=(1:n_methods).';
if ~isempty(options.methods)
    unknown=setdiff(options.methods,string(integrator_names));
    if ~isempty(unknown),error('mdemat:example:OdeMethod','Unknown method: %s.',join(unknown,', '));end
    keep=ismember(string(integrator_names),options.methods);
    all_integrators=all_integrators(keep);integrator_names=integrator_names(keep);
    integrator_types=integrator_types(keep);methodIndices=methodIndices(keep);n_methods=numel(all_integrators);
end
live=mdematstudy.LiveTrajectory(options.plot,string(mfilename),plotTimes=plotSchedule.RequestedTimes,reference=exact_solution);
control=mdemat.common.execution.currentControl();
if ~isempty(control),control.requestCases(n_methods);end

%% Solve with all integrators
printLine('Solving Prothero-Robinson equation with multiple integrator types...\n');
printLine('Implicit methods dt: %.3f\n', dt_implicit);
printLine('Explicit methods dt: %.3f\n', dt_explicit);
printLine('IMEX methods dt: %.3f\n', dt_imex);
printLine('Splitting methods dt: %.3f\n\n', dt_splitting);

% Storage for solutions and time values
U_solutions = cell(n_methods, 1);
t_solutions = cell(n_methods, 1);
referenceValues = cell(n_methods, 1);
runtimeReports = cell(n_methods, 1);

for i = 1:n_methods
    printLine('Solving with %s (%s)...\n', integrator_names{i}, integrator_types{i});

    integrator = all_integrators{i};
    integrator.reset();

    % Choose appropriate time step based on method type
    if strcmp(integrator_types{i}, 'Implicit')
        dt = dt_implicit;
    elseif strcmp(integrator_types{i}, 'Explicit')
        dt = dt_explicit;
    elseif strcmp(integrator_types{i}, 'IMEX')
        dt = dt_imex;
    else % Splitting
        dt = dt_splitting;
    end

    n_steps = ceil(final_time / dt);
    t_values = min((0:n_steps)*dt,final_time);

    % Initialize solution history
    integrator.update(u0);

    % Storage for this method
    U_current_method = zeros(1, n_steps + 1);
    U_current_method(1) = u0;

    % Time stepping
    tracker = mdemat.custom.execution.runtimeReport(runtimeSettings, ...
        initialTime=0, finalTime=final_time, scheme=string(mfilename), integrator=class(integrator));
    tracker.phase('Integration', true);
    try
        for k = 1:n_steps
            % Set timeline for integrator
            integrator.setTimeStep(dt=dt);

            % Call appropriate step method based on integrator type
            if strcmp(integrator_types{i}, 'Implicit')
                U_new = integrator.step(L=L, S=S, M=[]);
            elseif strcmp(integrator_types{i}, 'Explicit')
                % For explicit methods, treat everything as nonlinear term
                U_new = integrator.step(L=[], F=F_explicit, S=[], M=[]);
            elseif strcmp(integrator_types{i}, 'IMEX')
                U_new = integrator.step(L=L, F=[], S=S, M=[]);
            else % Splitting
                splitting_idx = methodIndices(i)-length(implicit_integrators) ...
                    -length(explicit_integrators)-length(imex_integrators);
                switch splitting_idx
                    case {1, 2} % ImplicitExplicit splitting
                        U_new = integrator.step(L=L_split, F=F_split, S=S_split, M=M_split);
                    case {3, 4} % ExplicitExplicit splitting
                        U_new = integrator.step(L=L_split_alt, F=F_split_alt, S=S_split_alt, M=M_split_alt);
                end
            end

            integrator.update(U_new);
            integrator.advance();
            % Match both stored trajectories and exact-reference samples to
            % the actual committed integration clock.
            t_values(k+1)=integrator.Time.Now;
            tracker.accepted(k, integrator.Time.Now);
            U_current_method(k + 1) = U_new;
            live.update(integrator_names{i},t_values,U_current_method,k+1,integrator.Time.Now>=final_time);
            control=mdemat.common.execution.currentControl();
            if ~isempty(control)
                accepted=struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}));
                capture=@()struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}), ...
                    'Times',t_values(1:k+1),'Trajectory',U_current_method(:,1:k+1), ...
                    'ReferenceValues',exact_solution(t_values(1:k+1)));
                mdematstudy.odeBoundary(integrator_names{i},integrator.Time.Now,k,accepted,struct('Dt',dt),capture);
                clear capture
            end
        end
    catch failure
        if strcmp(failure.identifier,'mdemat:execution:Stopped'),tracker.finish('PARTIAL');
        else,tracker.finish('FAILED', failure.identifier, failure.message);end
        rethrow(failure);
    end
    runtimeReports{i} = tracker.finish('COMPLETED');

    % Store results
    U_solutions{i} = U_current_method;
    t_solutions{i} = t_values;
    referenceValues{i}=exact_solution(t_values);
    if ~isempty(control)
        Method=string(integrator_names(1:i));Time=cellfun(@(times)times(end),t_solutions(1:i));
        AcceptedSteps=cellfun(@(r)r.AcceptedStep,runtimeReports(1:i));
        Seconds=cellfun(@(r)r.ElapsedSeconds,runtimeReports(1:i));
        completed=table(Method,Time,AcceptedSteps,Seconds);
        control.publishTables(struct('CompletedMethods',completed));
        control.completedCase(struct('Kind','case','Index',i,'Time',t_values(end),'Method',string(integrator_names{i})), ...
            struct('U',U_new,'Time',t_values(end),'Times',t_values,'Trajectory',U_current_method, ...
            'ReferenceValues',referenceValues{i}),runtimeReports{i});
        control.throwIfStopped();
    end
end

if options.plot
    %% Plot results

    % Define colors for different types
    colors_implicit = lines(length(implicit_integrators));
    colors_explicit = autumn(length(explicit_integrators));
    colors_imex = spring(length(imex_integrators));
    colors_splitting = cool(length(splitting_integrators));

    % Solution comparison
    mdemat.utils.visual.createFigure(name='Prothero-Robinson Solution',makeCurrent=true);
    % Plot exact solution
    t_exact = linspace(0, final_time, 1000);
    U_exact_fine = exact_solution(t_exact);
    plot(t_exact, U_exact_fine, 'k-', 'LineWidth', 3, 'DisplayName', 'Exact');
    hold on;

    % Plot numerical solutions
    color_idx = [1, 1, 1, 1]; % Index for each type
    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            style = '-';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            style = '--';
            color_idx(2) = color_idx(2) + 1;
        elseif strcmp(integrator_types{i}, 'IMEX')
            color = colors_imex(color_idx(3), :);
            style = '-.';
            color_idx(3) = color_idx(3) + 1;
        else % Splitting
            color = colors_splitting(color_idx(4), :);
            style = ':';
            color_idx(4) = color_idx(4) + 1;
        end

        plot(t_solutions{i}, U_solutions{i}, style, 'Color', color, ...
            'LineWidth', 1.5, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
    end

    xlabel('Time');
    ylabel('u(t)');
    title('Prothero-Robinson Equation Solution');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % Error comparison
    mdemat.utils.visual.createFigure(name='Prothero-Robinson Error',makeCurrent=true);
    color_idx = [1, 1, 1, 1]; % Reset index
    for i = 1:n_methods
        % Interpolate exact solution to match numerical time points
        U_exact_interp = referenceValues{i};
        absoluteError = abs(U_solutions{i} - U_exact_interp);

        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            style = '-';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            style = '--';
            color_idx(2) = color_idx(2) + 1;
        elseif strcmp(integrator_types{i}, 'IMEX')
            color = colors_imex(color_idx(3), :);
            style = '-.';
            color_idx(3) = color_idx(3) + 1;
        else % Splitting
            color = colors_splitting(color_idx(4), :);
            style = ':';
            color_idx(4) = color_idx(4) + 1;
        end

        semilogy(t_solutions{i}, absoluteError, style, 'Color', color, ...
            'LineWidth', 1.5, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end

    xlabel('Time');
    ylabel('Absolute Error');
    title('Error Comparison');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % Work-precision diagram (error vs computational cost)
    mdemat.utils.visual.createFigure(name='Prothero-Robinson Work-Precision',makeCurrent=true);
    final_errors = zeros(n_methods, 1);
    computational_costs = zeros(n_methods, 1);

    color_idx = [1, 1, 1, 1]; % Reset index
    for i = 1:n_methods
        % Compute final error
        U_exact_final = referenceValues{i}(end);
        final_errors(i) = abs(U_solutions{i}(end) - U_exact_final);

        % Estimate computational cost (number of function evaluations)
        n_steps_used = length(t_solutions{i}) - 1;
        if strcmp(integrator_types{i}, 'Implicit')
            % Implicit methods: assume one linear solve per step/stage
            computational_costs(i) = n_steps_used * all_integrators{i}.NStages;
        elseif strcmp(integrator_types{i}, 'Explicit')
            % Explicit methods: one function evaluation per stage
            computational_costs(i) = n_steps_used * all_integrators{i}.NStages;
        elseif strcmp(integrator_types{i}, 'IMEX')
            % IMEX methods: mix of explicit and implicit evaluations
            computational_costs(i) = n_steps_used * all_integrators{i}.NStages * 1.5;
        else % Splitting
            % Splitting methods: cost depends on factor integrators
            splitting_idx = methodIndices(i) - length(implicit_integrators) - length(explicit_integrators) - length(imex_integrators);
            integrator = all_integrators{i};
            total_cost = 0;
            for j = 1:integrator.NFactors
                factor = integrator.Factors{j};
                if isa(factor, 'mdemat.common.dae.structured.BeIntegrator')
                    % Implicit factor
                    factor_cost = factor.NStages * 2;
                else
                    % Explicit factor
                    factor_cost = factor.NStages;
                end
                total_cost = total_cost + factor_cost;
            end
            if mod(splitting_idx, 2) == 0 % Strang methods (even indices)
                computational_costs(i) = n_steps_used * total_cost * 1.5; % More sub-steps
            else % Lie-Trotter methods (odd indices)
                computational_costs(i) = n_steps_used * total_cost;
            end
        end

        % Plot point
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            marker = 'o';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            marker = 's';
            color_idx(2) = color_idx(2) + 1;
        elseif strcmp(integrator_types{i}, 'IMEX')
            color = colors_imex(color_idx(3), :);
            marker = '^';
            color_idx(3) = color_idx(3) + 1;
        else % Splitting
            color = colors_splitting(color_idx(4), :);
            marker = 'd';
            color_idx(4) = color_idx(4) + 1;
        end

        loglog(computational_costs(i), final_errors(i), marker, 'Color', color, ...
            'MarkerSize', 8, 'MarkerFaceColor', color, 'LineWidth', 1.5, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end

    xlabel('Estimated stage-count cost');
    ylabel('Final Error');
    title('Work-Precision Diagram');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

end

%% Error analysis
printLine('\n=== ERROR ANALYSIS ===\n');
printLine('Target t = %.1f; errors use each method''s actual accepted time.\n', final_time);
printLine('Exact solution at target: %.6f\n\n', exact_solution(final_time));

printLine('%-15s | %-8s | %-12s | %-12s | %-8s\n', ...
    'Method', 'Type', 'Final Value', 'Error', 'Steps');
printLine('%s\n', repmat('-', 1, 70));

for i = 1:n_methods
    final_value = U_solutions{i}(end);
    final_error = abs(final_value - referenceValues{i}(end));
    n_steps_used = length(t_solutions{i}) - 1;

    printLine('%-15s | %-8s | %12.6f | %12.2e | %8d\n', ...
        integrator_names{i}, integrator_types{i}, final_value, final_error, n_steps_used);
end
result = struct('schemaVersion', 1, 'names', {integrator_names}, ...
    'types', {integrator_types}, 'times', {t_solutions}, 'solutions', {U_solutions}, ...
    'finalTime', final_time, 'exactFinal', exact_solution(final_time), ...
    'finalErrors', cellfun(@(u,reference) abs(u(end)-reference(end)), U_solutions,referenceValues));
result.referenceValues=referenceValues;

% Error identity is the final absolute error for the supplied exact scalar solution.
steps = cellfun(@(t) numel(t)-1, t_solutions);
elapsed = cellfun(@(r) r.StageSeconds.Integration, runtimeReports);
finalValues = cellfun(@(u) u(end), U_solutions);
assessmentTables = struct('FinalError', table(string(integrator_names(:)), ...
    string(integrator_types(:)), finalValues, result.finalErrors(:), steps, elapsed, ...
    'VariableNames', {'Method', 'Type', 'FinalValue', 'AbsoluteError', 'AcceptedSteps', 'Seconds'}));
assessmentTables.FinalError.Properties.UserData = struct('Field', 'u', ...
    'Comparison', 'exact', 'Reference', 'exp(-t)', 'Time', final_time, ...
    'TargetTime',final_time,'AcceptedTimes',cellfun(@(t)t(end),t_solutions(:)), ...
    'ErrorNorm', 'scalar absolute error', 'TimingScope', 'Instrumented integration stage');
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
result.lambda=lambda;
result.ResearchStudy = struct('Lambda',lambda,'FinalTime',final_time,'ImplicitStep',dt_implicit,'ExplicitStep',dt_explicit,'ImexStep',dt_imex,'SplittingStep',dt_splitting);

% The outer contract is identical for every example; method data remain explicit.
if options.plot
    mdematstudy.styleMethodFigures(setdiff(findall(groot,'Type','figure'),originalFigures), ...
        string(integrator_names));
end
result.StudyElapsedSeconds = toc(studyClock);
raw=result;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","protheroRobinsonExample","notApplicable", ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
result.Details.Options=optionInfo;
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end
