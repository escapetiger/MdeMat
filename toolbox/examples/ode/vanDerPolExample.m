function result = vanDerPolExample(options)
%% vanDerPolExample.m
% Solve the Van der Pol oscillator using multiple integrator types
%
% Problem: d²u/dt² - μ(1-u²)du/dt + u = 0
% Rewritten as first-order system:
%   du₁/dt = u₂
%   du₂/dt = μ(1-u₁²)u₂ - u₁
%
% This is a classic nonlinear stiff oscillator problem.
% Tests implicit, explicit, and IMEX integrators.

arguments
    options.initialState (1,2) double {mustBeReal,mustBeFinite}
    options.methods (1,:) string {mustBeMember(options.methods,[ ...
        "Be","Bdf2","Bdf3","Sdirk2","Sdirk3", ...
        "Fe","Heun","Exrk4","Ssprk3","Ars111", ...
        "Ars222","Ars443"])}
    options.plot (1, 1) logical
    options.verbose (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.mu (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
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
mu = options.mu;                  % Stiffness parameter (try 1, 5, 10)
final_time = options.finalTime;

% Initial conditions
u0 = options.initialState(:);             % [position; velocity]

% For implicit methods: treat everything implicitly
L_implicit = sparse([0, 1; -1, 0]);  % Linear part
S_implicit = @(u, ~) [0; mu * (1 - u(1)^2) * u(2)];  % Nonlinear source

% For explicit methods: combine everything
F_explicit = @(u, ~) [u(2); mu * (1 - u(1)^2) * u(2) - u(1)];

% For IMEX methods: split linear and nonlinear parts
L_imex = sparse([0, 1; -1, 0]);      % Linear part (implicit)
F_imex = @(u, ~) [0; mu * (1 - u(1)^2) * u(2)];  % Nonlinear part (explicit)

printLine('=== VAN DER POL OSCILLATOR ===\n');
printLine('Parameter μ = %g\n', mu);
printLine('Integration time: 0 to %g\n', final_time);

%% Setup integrators
% Different time steps based on stability requirements
dt_implicit = options.implicitStep;      % Larger step for implicit methods
dt_explicit = options.explicitStep;      % Smaller step for explicit methods
dt_imex = options.imexStep;          % Intermediate step for IMEX methods


% Implicit integrators
implicit_integrators = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.Bdf2Integrator(final_time)
    mdemat.common.dae.structured.Bdf3Integrator(final_time)
    mdemat.common.dae.structured.Sdirk2Integrator(final_time)
    mdemat.common.dae.structured.Sdirk3Integrator(final_time)
};

% Explicit integrators
explicit_integrators = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.HeunIntegrator(final_time)
    mdemat.common.dae.structured.Exrk4Integrator(final_time)
    mdemat.common.dae.structured.Ssprk3Integrator(final_time)
};

% IMEX integrators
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

% Explicit selection preserves every concrete method's actual stage implementation.
if ~isempty(options.methods)
    unknown=setdiff(options.methods,string(integrator_names));
    if ~isempty(unknown),error('mdemat:example:OdeMethod','Unknown method: %s.',join(unknown,', '));end
    keep=ismember(string(integrator_names),options.methods);
    all_integrators=all_integrators(keep);integrator_names=integrator_names(keep);
    integrator_types=integrator_types(keep);n_methods=numel(all_integrators);
end
live=mdematstudy.LiveTrajectory(options.plot,string(mfilename),plotTimes=plotSchedule.RequestedTimes);
control=mdemat.common.execution.currentControl();
if ~isempty(control),control.requestCases(n_methods);end

%% Solve with all integrators
printLine('\nSolving with multiple integrator types...\n');
printLine('Implicit methods dt: %.3f\n', dt_implicit);
printLine('Explicit methods dt: %.3f\n', dt_explicit);
printLine('IMEX methods dt: %.3f\n\n', dt_imex);

% Storage for solutions
U_solutions = cell(n_methods, 1);
t_solutions = cell(n_methods, 1);
computational_times = zeros(n_methods, 1);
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
    t_values = min((0:n_steps)*dt,final_time);

    % Initialize solution history
    integrator.update(u0);

    % Storage for this method
    U_current_method = zeros(2, n_steps + 1);
    U_current_method(:, 1) = u0;

    % Time stepping
    tracker = mdemat.custom.execution.runtimeReport(runtimeSettings, ...
        initialTime=0, finalTime=final_time, scheme=string(mfilename), integrator=class(integrator));
    tracker.phase('Integration', true);
    loopClock = tic;
    try
        for k = 1:n_steps
            integrator.setTimeStep(dt=dt);

            % Call appropriate step method based on integrator type
            if strcmp(integrator_types{i}, 'Implicit')
                % Candidate-state callbacks preserve nonlinear stage equations.
                U_new = integrator.step(L=L_implicit, F=S_implicit, S=[], M=[]);
            elseif strcmp(integrator_types{i}, 'Explicit')
                % Treat everything explicitly
                U_new = integrator.step(L=[], F=F_explicit, S=[], M=[]);
            else % IMEX
                % Split: linear part implicit, nonlinear part explicit
                U_new = integrator.step(L=L_imex, F=F_imex, S=[], M=[]);
            end

            integrator.update(U_new);
            integrator.advance();
            % History labels are the committed clock, not independently
            % rounded products of the nominal step size.
            t_values(k+1)=integrator.Time.Now;
            tracker.accepted(k, integrator.Time.Now);
            U_current_method(:, k + 1) = U_new;
            live.update(integrator_names{i},t_values,U_current_method,k+1,integrator.Time.Now>=final_time);
            control=mdemat.common.execution.currentControl();
            if ~isempty(control)
                accepted=struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}));
                capture=@()struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}), ...
                    'Times',t_values(1:k+1),'Trajectory',U_current_method(:,1:k+1));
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
    computational_times(i) = toc(loopClock);

    % Store results
    U_solutions{i} = U_current_method;
    t_solutions{i} = t_values;
    if ~isempty(control)
        Method=string(integrator_names(1:i));Time=final_time*ones(i,1);
        AcceptedSteps=cellfun(@(r)r.AcceptedStep,runtimeReports(1:i));
        Seconds=cellfun(@(r)r.ElapsedSeconds,runtimeReports(1:i));
        completed=table(Method,Time,AcceptedSteps,Seconds);
        control.publishTables(struct('CompletedMethods',completed));
        control.completedCase(struct('Kind','case','Index',i,'Time',final_time,'Method',string(integrator_names{i})), ...
            struct('U',U_new,'Time',final_time,'Times',t_values,'Trajectory',U_current_method),runtimeReports{i});
        control.throwIfStopped();
    end

    printLine('  Completed in %.3f seconds (%d steps)\n', computational_times(i), n_steps);
end

if options.plot
    %% Plot results

    % Define colors for different types
    colors_implicit = lines(length(implicit_integrators));
    colors_explicit = autumn(length(explicit_integrators));
    colors_imex = spring(length(imex_integrators));

    % Time series - Position
    mdemat.utils.visual.createFigure(name='Van der Pol Position',makeCurrent=true);
    color_idx = [1, 1, 1]; % Index for each type
    for i = 1:n_methods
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

        plot(t_solutions{i}, U_solutions{i}(1, :), style, 'Color', color, ...
            'LineWidth', 1.2, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    xlabel('Time');
    ylabel('u₁ (position)');
    title('Position vs Time');
    legend('Location', 'best', 'FontSize', 7);
    grid on;

    % Time series - Velocity
    mdemat.utils.visual.createFigure(name='Van der Pol Velocity',makeCurrent=true);
    color_idx = [1, 1, 1]; % Reset index
    for i = 1:n_methods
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

        plot(t_solutions{i}, U_solutions{i}(2, :), style, 'Color', color, ...
            'LineWidth', 1.2, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    xlabel('Time');
    ylabel('u₂ (velocity)');
    title('Velocity vs Time');
    legend('Location', 'best', 'FontSize', 7);
    grid on;

    % Phase portraits by method type
    method_types = {'Implicit', 'Explicit', 'IMEX'};
    colors_by_type = {colors_implicit, colors_explicit, colors_imex};

    for type_idx = 1:3
        mdemat.utils.visual.createFigure(name="Van der Pol Phase: "+string(method_types{type_idx}),makeCurrent=true);

        type_name = method_types{type_idx};
        type_indices = find(strcmp(integrator_types, type_name));
        colors = colors_by_type{type_idx};

        color_idx = 1;
        for i = type_indices'
            plot(U_solutions{i}(1, :), U_solutions{i}(2, :), '-', ...
                'Color', colors(color_idx, :), 'LineWidth', 1.5, ...
                'DisplayName', integrator_names{i});
            hold on;
            color_idx = color_idx + 1;
        end

        plot(u0(1), u0(2), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k', ...
            'DisplayName', 'Initial point');
        xlabel('u₁ (position)');
        ylabel('u₂ (velocity)');
        title([type_name ' Methods - Phase Portrait']);
        legend('Location', 'best', 'FontSize', 7);
        grid on;
        axis equal;
    end

    % Energy-like quantity evolution
    mdemat.utils.visual.createFigure(name='Van der Pol Pseudo-energy',makeCurrent=true);
    color_idx = [1, 1, 1]; % Reset index
    for i = 1:n_methods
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

        energy = 0.5 * (U_solutions{i}(1, :).^2 + U_solutions{i}(2, :).^2);
        plot(t_solutions{i}, energy, style, 'Color', color, ...
            'LineWidth', 1.2, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    xlabel('Time');
    ylabel('Energy-like quantity');
    title('Pseudo-energy Evolution');
    legend('Location', 'best', 'FontSize', 7);
    grid on;

    % Computational cost comparison
    mdemat.utils.visual.createFigure(name='Van der Pol Computational Cost',makeCurrent=true);
    color_idx = [1, 1, 1]; % Reset index
    bar_colors = zeros(n_methods, 3);
    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            bar_colors(i, :) = colors_implicit(color_idx(1), :);
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            bar_colors(i, :) = colors_explicit(color_idx(2), :);
            color_idx(2) = color_idx(2) + 1;
        else % IMEX
            bar_colors(i, :) = colors_imex(color_idx(3), :);
            color_idx(3) = color_idx(3) + 1;
        end
    end

    bar_handle = bar(1:n_methods, computational_times, 'FaceColor', 'flat');
    bar_handle.CData = bar_colors;
    set(gca, 'XTick', 1:n_methods);
    set(gca, 'XTickLabel', integrator_names);
    xtickangle(45);
    ylabel('Computational Time (seconds)');
    title('Computational Cost');
    grid on;

    % Method comparison - orbit overlay
    mdemat.utils.visual.createFigure(name='Van der Pol Phase Comparison',makeCurrent=true);
    % Show comparison of all methods on same phase portrait
    color_idx = [1, 1, 1];
    for i = 1:min(n_methods, 6)  % Limit to first 6 for readability
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            style = '-';
            if color_idx(1) < size(colors_implicit, 1)
                color_idx(1) = color_idx(1) + 1;
            end
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            style = '--';
            if color_idx(2) < size(colors_explicit, 1)
                color_idx(2) = color_idx(2) + 1;
            end
        else % IMEX
            color = colors_imex(color_idx(3), :);
            style = '-.';
            if color_idx(3) < size(colors_imex, 1)
                color_idx(3) = color_idx(3) + 1;
            end
        end

        plot(U_solutions{i}(1, :), U_solutions{i}(2, :), style, ...
            'Color', color, 'LineWidth', 1.2, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    plot(u0(1), u0(2), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k', ...
        'DisplayName', 'Initial point');
    xlabel('u₁ (position)');
    ylabel('u₂ (velocity)');
    title('Method Comparison - Phase Portrait');
    legend('Location', 'best', 'FontSize', 7);
    grid on;
    axis equal;

    % Amplitude evolution (envelope detection)
    mdemat.utils.visual.createFigure(name='Van der Pol Amplitude',makeCurrent=true);
    color_idx = [1, 1, 1];
    for i = 1:n_methods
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

        % Compute amplitude (distance from origin)
        amplitude = sqrt(U_solutions{i}(1, :).^2 + U_solutions{i}(2, :).^2);
        plot(t_solutions{i}, amplitude, style, 'Color', color, ...
            'LineWidth', 1.2, 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    xlabel('Time');
    ylabel('Amplitude');
    title('Amplitude Evolution');
    legend('Location', 'best', 'FontSize', 7);
    grid on;

    % Step size comparison
    mdemat.utils.visual.createFigure(name='Van der Pol Step Size',makeCurrent=true);
    step_sizes = [dt_implicit * ones(length(implicit_integrators), 1); ...
                  dt_explicit * ones(length(explicit_integrators), 1); ...
                  dt_imex * ones(length(imex_integrators), 1)];

    bar_handle = bar(1:n_methods, step_sizes, 'FaceColor', 'flat');
    bar_handle.CData = bar_colors;
    set(gca, 'XTick', 1:n_methods);
    set(gca, 'XTickLabel', integrator_names);
    xtickangle(45);
    ylabel('Time Step Size');
    title('Step Size Used');
    grid on;

    % Final orbit comparison - zoomed
    mdemat.utils.visual.createFigure(name='Van der Pol Final Orbits',makeCurrent=true);
    % Show final portion of orbits to check steady state
    final_portion = 0.8;  % Last 20% of simulation
    color_idx = [1, 1, 1];
    for i = 1:n_methods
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

        n_pts = size(U_solutions{i}, 2);
        start_idx = max(1,round(final_portion*n_pts));
        plot(U_solutions{i}(1, start_idx:end), U_solutions{i}(2, start_idx:end), ...
            style, 'Color', color, 'LineWidth', 1.2, ...
            'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end
    xlabel('u₁ (position)');
    ylabel('u₂ (velocity)');
    title('Final Orbits (Steady State)');
    legend('Location', 'best', 'FontSize', 7);
    grid on;
    axis equal;

    % Efficiency comparison (accuracy vs cost)
    mdemat.utils.visual.createFigure(name='Van der Pol Efficiency',makeCurrent=true);
    % Terminal state norm is a diagnostic, not a reference-solution error.
    final_amplitudes = zeros(n_methods, 1);
    color_idx = [1, 1, 1];

    for i = 1:n_methods
        final_amplitudes(i) = sqrt(U_solutions{i}(1, end)^2 + U_solutions{i}(2, end)^2);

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

        scatter(computational_times(i), final_amplitudes(i), 100, color, ...
            marker, 'filled', 'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
        hold on;
    end

    xlabel('Computational Time (seconds)');
    ylabel('Final Amplitude');
    title('Efficiency Comparison');
    legend('Location', 'best', 'FontSize', 7);
    grid on;

    %% Analysis
    printLine('\n=== SOLUTION ANALYSIS ===\n');

    % Inspect the last quarter of each method's own sampled trajectory.

    method_types = {'Implicit', 'Explicit', 'IMEX'};
    printLine('\nLimit cycle analysis by method type:\n');

    for type_idx = 1:3
        type_name = method_types{type_idx};
        type_indices = find(strcmp(integrator_types, type_name));

        if isempty(type_indices)
            continue;
        end

        printLine('\n--- %s METHODS ---\n', upper(type_name));

        for i = type_indices'
            period_start = max(1, floor(0.75*numel(t_solutions{i})));
            u1_final = U_solutions{i}(1, period_start:end);

            % Find approximate amplitude and period
            localPeaks = islocalmax(u1_final, 'MinSeparation', ...
                max(1,round(0.1*numel(u1_final))), 'FlatSelection','center');
            max_indices = find(localPeaks);
            peaks = u1_final(max_indices);
            if length(max_indices) >= 2
                finalTimes = t_solutions{i}(period_start:end);
                estimated_period = mean(diff(finalTimes(max_indices)));
                estimated_amplitude = mean(peaks);

                printLine('%s:\n', integrator_names{i});
                printLine('  Estimated period: %.2f\n', estimated_period);
                printLine('  Estimated amplitude: %.2f\n', estimated_amplitude);
                printLine('  Final amplitude: %.2f\n', final_amplitudes(i));
                printLine('  Computational time: %.3f s\n', computational_times(i));
            else
                printLine('%s:\n', integrator_names{i});
                printLine('  Solution may not have reached steady limit cycle yet.\n');
                printLine('  Final amplitude: %.2f\n', final_amplitudes(i));
                printLine('  Computational time: %.3f s\n', computational_times(i));
            end
        end
    end

    % Compare methods across types
    printLine('\n=== METHOD COMPARISON ACROSS TYPES ===\n');

    % Compare a rough phase-space-radius heuristic without an accuracy claim.
    target_amplitude = 2.0;  % Approximate expected amplitude for this μ
    amplitude_errors = abs(final_amplitudes - target_amplitude);
    [~, most_accurate_idx] = min(amplitude_errors);

    printLine('Closest method to heuristic radius 2: %s (%s)\n', ...
        integrator_names{most_accurate_idx}, integrator_types{most_accurate_idx});
    printLine('  Distance from heuristic radius (not solution error): %.4f\n', amplitude_errors(most_accurate_idx));

    % This score is a heuristic diagnostic, not a verified work-precision metric.
    efficiency = 1 ./ (amplitude_errors .* computational_times);
    [~, most_efficient_idx] = max(efficiency);

    printLine('Largest heuristic score per measured second: %s (%s)\n', ...
        integrator_names{most_efficient_idx}, integrator_types{most_efficient_idx});
    printLine('  Efficiency metric: %.2f\n', efficiency(most_efficient_idx));

    % Summary by type
    printLine('\nSummary by method type:\n');
    for type_idx = 1:3
        type_name = method_types{type_idx};
        type_indices = find(strcmp(integrator_types, type_name));

        if ~isempty(type_indices)
            avg_time = mean(computational_times(type_indices));
            avg_amplitude = mean(final_amplitudes(type_indices));

            if strcmp(type_name, 'Implicit')
                dt_used = dt_implicit;
            elseif strcmp(type_name, 'Explicit')
                dt_used = dt_explicit;
            else
                dt_used = dt_imex;
            end

            printLine('%s methods:\n', type_name);
            printLine('  Average computation time: %.3f s\n', avg_time);
            printLine('  Average final amplitude: %.3f\n', avg_amplitude);
            printLine('  Time step used: %.3f\n', dt_used);
            printLine('  Number of methods: %d\n', length(type_indices));
        end
    end

    printLine('\nVan der Pol oscillator analysis completed with μ = %g.\n', mu);
end

result = struct('schemaVersion', 1, 'names', {integrator_names}, ...
    'types', {integrator_types}, 'times', {t_solutions}, 'solutions', {U_solutions}, ...
    'finalTime', final_time, 'mu', mu, 'elapsedSeconds', computational_times);

% A terminal phase-space norm is a diagnostic, not an error against a known limit cycle.
finalValues = cell2mat(cellfun(@(u) u(:, end), U_solutions, 'UniformOutput', false).');
stateNorm = sqrt(sum(abs(finalValues).^2, 1)).';
steps = cellfun(@(r) r.AcceptedStep, runtimeReports);
assessmentTables = struct('TransientDiagnostics', table(string(integrator_names(:)), ...
    string(integrator_types(:)), finalValues(1, :).', finalValues(2, :).', stateNorm, ...
    computational_times, steps, 'VariableNames', {'Method', 'Type', 'Position', ...
    'Velocity', 'StateNorm', 'Seconds', 'AcceptedSteps'}));
assessmentTables.TransientDiagnostics.Properties.UserData = struct('Time', final_time, ...
    'Mu', mu, 'Interpretation', 'Terminal phase-space state norm; no reference-solution accuracy claim', ...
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
result.initialState=u0;
result.ResearchStudy = struct('InitialState',u0,'Mu',mu,'FinalTime',final_time,'ImplicitStep',dt_implicit,'ExplicitStep',dt_explicit,'ImexStep',dt_imex);

% The outer contract is identical for every example; method data remain explicit.
if options.plot
    mdematstudy.styleMethodFigures(setdiff(findall(groot,'Type','figure'),originalFigures), ...
        string(integrator_names));
end
result.StudyElapsedSeconds = toc(studyClock);
raw=result;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","vanDerPolExample","notApplicable", ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
result.Details.Options=optionInfo;
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end
