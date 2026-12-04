function result = protheroRobinsonConvergenceStudy(options)
%% protheroRobinsonConvergenceStudy.m
% Convergence order analysis for all integrator types
%
% Tests the theoretical convergence orders of different methods
% using the Prothero-Robinson equation with known exact solution.
% Includes explicit, implicit, IMEX, and splitting integrators.

arguments
    options.lambda (1,1) double {mustBeReal,mustBeFinite}
    options.methods (1,:) string {mustBeMember(options.methods,[ ...
        "Be","Bdf2","Bdf3","Imp","Sdirk2", ...
        "Sdirk3","Sdirk4","Esdirk3","Fe","Emp", ...
        "Heun","Ssprk2","Ssprk3","Exrk4","Ars111", ...
        "Ars222","Ars443","LieTrotter","Strang"])}
    options.plot (1, 1) logical
    options.verbose (1, 1) logical
    options.outputDirectory (1, 1) string
    options.overwrite (1, 1) logical
    options.finalTime (1,1) double {mustBeReal,mustBeFinite,mustBePositive}
    options.implicitSteps (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.explicitSteps (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.imexSteps (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.splittingSteps (1,:) double {mustBeReal,mustBeFinite,mustBePositive}
    options.runtime (1,1) {mdemat.utils.analyze.mustBeProgressSource}
    options.plotTimes (1,:) double {mustBeReal,mustBeFinite,mustBeNonnegative}
    options.plotInterval double {mustBeReal,mustBeFinite,mustBePositive,mustBeScalarOrEmpty}
    options.configFile (1,1) string
end
[options,optionInfo]=mdemat.application.experiment.resolveOptions(mfilename('fullpath'),options);
plotSchedule=mdemat.application.experiment.observationPlan(options);
callerPath=path;examplePath=onCleanup(@()path(callerPath));
addpath(fileparts(fileparts(mfilename('fullpath'))));
for sequence={options.implicitSteps,options.explicitSteps,options.imexSteps,options.splittingSteps}
    steps=sequence{1};
    assert(~isempty(steps)&&all(diff(steps)<0),'mdemat:examples:ResearchStudy', ...
        'Convergence step sequences must be nonempty and strictly decreasing.');
end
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
lambda = options.lambda;            % Moderate stiffness
phi = @(t) exp(-t);
phi_prime = @(t) -exp(-t);
u0 = 1;
final_time = options.finalTime;

% For implicit and IMEX methods
L = lambda;
S = @(u, t) -lambda * phi(t) + phi_prime(t);

% For explicit methods - combined into nonlinear term
F = @(u, t) lambda * (u - phi(t)) + phi_prime(t);

% Exact solution
exact_solution = @(t) exp(-t);

%% Setup integrators
% Implicit integrators
implicit_integrators = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.Bdf2Integrator(final_time)
    mdemat.common.dae.structured.Bdf3Integrator(final_time)
    mdemat.common.dae.structured.ImpIntegrator(final_time)
    mdemat.common.dae.structured.Sdirk2Integrator(final_time)
    mdemat.common.dae.structured.Sdirk3Integrator(final_time)
    mdemat.common.dae.structured.Sdirk4Integrator(final_time)
    mdemat.common.dae.structured.Esdirk3Integrator(final_time)
};

% Explicit integrators
explicit_integrators = {
    mdemat.common.dae.structured.FeIntegrator(final_time)
    mdemat.common.dae.structured.EmpIntegrator(final_time)
    mdemat.common.dae.structured.HeunIntegrator(final_time)
    mdemat.common.dae.structured.Ssprk2Integrator(final_time)
    mdemat.common.dae.structured.Ssprk3Integrator(final_time)
    mdemat.common.dae.structured.Exrk4Integrator(final_time)
};

% IMEX integrators
imex_integrators = {
    mdemat.common.dae.structured.Ars111Integrator(final_time)
    mdemat.common.dae.structured.Ars222Integrator(final_time)
    mdemat.common.dae.structured.Ars443Integrator(final_time)
};

% Splitting integrators (test with same problem structure)
splitting_integrators = {
    mdemat.common.splitting.LieTrotterIntegrator(factors={...
        mdemat.common.dae.structured.BeIntegrator(final_time), ...
        mdemat.common.dae.structured.FeIntegrator(final_time)})
    mdemat.common.splitting.StrangIntegrator(factors={...
        mdemat.common.dae.structured.Sdirk2Integrator(final_time), ...
        mdemat.common.dae.structured.HeunIntegrator(final_time)})
};

% Combine all integrators
all_integrators = [implicit_integrators; explicit_integrators; imex_integrators; splitting_integrators];
n_methods = length(all_integrators);

% Extract integrator names and types
integrator_names = cell(n_methods, 1);
integrator_types = cell(n_methods, 1);

for i = 1:n_methods
    class_name = class(all_integrators{i});
    name_parts = strsplit(class_name, '.');
    base_name = name_parts{end};

    % Determine type
    if i <= length(implicit_integrators)
        integrator_types{i} = 'Implicit';
        integrator_names{i} = strrep(base_name, 'Integrator', '');
    elseif i <= length(implicit_integrators) + length(explicit_integrators)
        integrator_types{i} = 'Explicit';
        integrator_names{i} = strrep(base_name, 'Integrator', '');
    elseif i <= length(implicit_integrators) + length(explicit_integrators) + length(imex_integrators)
        integrator_types{i} = 'IMEX';
        integrator_names{i} = strrep(base_name, 'Integrator', '');
    else % Splitting methods
        integrator_types{i} = 'Splitting';
        if contains(base_name, 'LieTrotter')
            integrator_names{i} = 'LieTrotter';
        else
            integrator_names{i} = 'Strang';
        end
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
live=mdematstudy.LiveTrajectory(options.plot,string(mfilename),plotTimes=plotSchedule.RequestedTimes,reference=exact_solution);
control=mdemat.common.execution.currentControl();


%% Step sizes for convergence study
% Different ranges for different method types due to stability constraints
dt_implicit = options.implicitSteps;
dt_explicit = options.explicitSteps;  % Smaller due to stability
dt_imex = options.imexSteps;     % Intermediate
dt_splitting = options.splittingSteps; % Similar to IMEX


if ~isempty(control)
    counts=struct('Implicit',numel(dt_implicit),'Explicit',numel(dt_explicit), ...
        'IMEX',numel(dt_imex),'Splitting',numel(dt_splitting));
    control.requestCases(sum(cellfun(@(name)counts.(name),integrator_types)));
end

%% Convergence Study
printLine('=== CONVERGENCE ORDER ANALYSIS ===\n\n');
printLine('Note: Different step size ranges used due to stability constraints:\n');
printLine('  Implicit: dt ∈ [%.5f, %.2f]\n', min(dt_implicit), max(dt_implicit));
printLine('  Explicit: dt ∈ [%.6f, %.2f]\n', min(dt_explicit), max(dt_explicit));
printLine('  IMEX:     dt ∈ [%.6f, %.2f]\n', min(dt_imex), max(dt_imex));
printLine('  Splitting: dt ∈ [%.6f, %.2f]\n\n', min(dt_splitting), max(dt_splitting));

% Storage for errors
errors = cell(n_methods, 1);
dt_values_used = cell(n_methods, 1);
observed_orders = NaN(n_methods, 1);
failures = cell(n_methods, 1);
runtimeReports = cell(n_methods, numel(dt_implicit));

for i = 1:n_methods
    printLine('Testing %s (%s, theoretical order %d)...\n', ...
        integrator_names{i}, integrator_types{i}, all_integrators{i}.Order);

    integrator = all_integrators{i};

    % Choose appropriate step sizes based on method type
    if strcmp(integrator_types{i}, 'Explicit')
        dt_values = dt_explicit;
    elseif strcmp(integrator_types{i}, 'IMEX')
        dt_values = dt_imex;
    elseif strcmp(integrator_types{i}, 'Splitting')
        dt_values = dt_splitting;
    else
        dt_values = dt_implicit;
    end

    n_dt = length(dt_values);
    dt_values_used{i} = dt_values;
    errors{i} = zeros(1, n_dt);
    failures{i} = cell(1, n_dt);

    for j = 1:n_dt
        dt = dt_values(j);

        integrator.reset();

        % Initialize
        integrator.update(u0);

        % Time stepping
        n_steps = ceil(final_time / dt);
        U_current = u0;
        captureTrace=options.plot||~isempty(control);
        if captureTrace
            traceTimes=zeros(1,2001);traceValues=zeros(1,2001);
            traceValues(1)=u0;traceCount=1;traceStride=max(1,ceil(n_steps/1999));
        end

        tracker = mdemat.custom.execution.runtimeReport(runtimeSettings, ...
                initialTime=0, finalTime=final_time, scheme=string(mfilename), integrator=class(integrator));
        tracker.phase('Integration', true);
        try
            for k = 1:n_steps
                % Set time step
                integrator.setTimeStep(dt=dt);

                % Call appropriate step method based on integrator type
                if strcmp(integrator_types{i}, 'Implicit')
                    U_new = integrator.step(L=L, S=S, M=[]);
                elseif strcmp(integrator_types{i}, 'Explicit')
                    % For explicit methods, treat everything as nonlinear term
                    U_new = integrator.step(L=[], F=F, S=[], M=[]);
                elseif strcmp(integrator_types{i}, 'IMEX')
                    U_new = integrator.step(L=L, F=[], S=S, M=[]);
                else % Splitting
                    % Split the problem: linear part + source part
                    L_split = {L, []};
                    F_split = {[], []};
                    S_split = {[], S};
                    M_split = {[], []};
                    U_new = integrator.step(L=L_split, F=F_split, S=S_split, M=M_split);
                end

                integrator.update(U_new);
                integrator.advance();
                tracker.accepted(k, integrator.Time.Now);
                U_current = U_new;
                if captureTrace
                    slot=traceCount+1;traceTimes(slot)=integrator.Time.Now;traceValues(slot)=U_new;
                    if mod(k,traceStride)==0,traceCount=slot;end
                    if options.plot
                        live.update(string(integrator_names{i})+" / dt="+dt,traceTimes,traceValues,slot,integrator.Time.Now>=final_time);
                    end
                end
                accepted=struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}),'Dt',dt);
                if ~isempty(control)
                    capture=@()struct('U',U_new,'Time',integrator.Time.Now,'Method',string(integrator_names{i}),'Dt',dt, ...
                        'Times',traceTimes(1:slot),'Trajectory',traceValues(1:slot), ...
                        'ReferenceValues',exact_solution(traceTimes(1:slot)));
                    mdematstudy.odeBoundary(integrator_names{i},integrator.Time.Now,k,accepted,tracker.snapshot(),capture);
                    clear capture
                end
            end

            % Compute error
            exact_final = exact_solution(final_time);
            errors{i}(j) = abs(U_current - exact_final);
            runtimeReports{i, j} = tracker.finish('COMPLETED');
            if ~isempty(control)
                row=table(string(integrator_names{i}),dt,final_time,errors{i}(j), ...
                    'VariableNames',{'Method','Dt','Time','AbsoluteError'});
                if ~exist('completedRefinements','var'),completedRefinements=row;else,completedRefinements=[completedRefinements;row];end
                control.publishTables(struct('CompletedRefinements',completedRefinements));
                caseValue=struct('U',U_current,'Time',integrator.Time.Now,'Dt',dt,'Method',string(integrator_names{i}), ...
                    'Times',traceTimes(1:slot),'Trajectory',traceValues(1:slot), ...
                    'ReferenceValues',exact_solution(traceTimes(1:slot)));
                control.completedCase(struct('Kind','case','Index',j,'Time',integrator.Time.Now,'Method',string(integrator_names{i})), ...
                    caseValue,runtimeReports{i,j});
                control.throwIfStopped();
            end

        catch ME
            if strcmp(ME.identifier,'mdemat:execution:Stopped')
                tracker.finish('PARTIAL');rethrow(ME);
            end
            runtimeReports{i, j} = tracker.finish('FAILED', ME.identifier, ME.message);
            failures{i}{j} = ME.message;
            printLine('    Error at dt=%.6f: %s\n', dt, ME.message);
            errors{i}(j) = NaN;
        end
    end

    % Compute observed convergence order
    log_dt = log(dt_values);
    log_err = log(errors{i});

    % Use last 4 points for slope calculation (more stable)
    valid_indices = ~isinf(log_err) & ~isnan(log_err) & errors{i} > 0;
    if sum(valid_indices) >= 3
        valid_log_dt = log_dt(valid_indices);
        valid_log_err = log_err(valid_indices);

        if length(valid_log_dt) >= 4
            last_indices = (length(valid_log_dt)-3):length(valid_log_dt);
        else
            last_indices = 1:length(valid_log_dt);
        end

        p = polyfit(valid_log_dt(last_indices), valid_log_err(last_indices), 1);
        observed_order = p(1);
    else
        observed_order = NaN;
    end

    observed_orders(i) = observed_order;
    if ~isnan(observed_order)
        printLine('  Observed order: %.2f (theoretical: %d)\n', ...
            observed_order, all_integrators{i}.Order);
    else
        printLine('  Observed order: N/A (insufficient valid data)\n');
    end
end

if options.plot
    %% Plot convergence results

    % Define colors for different types
    colors_implicit = lines(length(implicit_integrators));
    colors_explicit = autumn(length(explicit_integrators));
    colors_imex = spring(length(imex_integrators));
    colors_splitting = winter(length(splitting_integrators));

    % Main convergence plot
    mdemat.utils.visual.createFigure(name='Convergence: All Method Types',makeCurrent=true);
    color_idx = [1, 1, 1, 1]; % Index for each type

    for i = 1:n_methods
        if strcmp(integrator_types{i}, 'Implicit')
            color = colors_implicit(color_idx(1), :);
            marker = 'o';
            style = '-';
            color_idx(1) = color_idx(1) + 1;
        elseif strcmp(integrator_types{i}, 'Explicit')
            color = colors_explicit(color_idx(2), :);
            marker = 's';
            style = '--';
            color_idx(2) = color_idx(2) + 1;
        elseif strcmp(integrator_types{i}, 'IMEX')
            color = colors_imex(color_idx(3), :);
            marker = '^';
            style = '-.';
            color_idx(3) = color_idx(3) + 1;
        else % Splitting
            color = colors_splitting(color_idx(4), :);
            marker = 'd';
            style = ':';
            color_idx(4) = color_idx(4) + 1;
        end

        dt_vals = dt_values_used{i};
        err_vals = errors{i};
        valid_indices = err_vals > 0 & ~isnan(err_vals) & ~isinf(err_vals);

        if sum(valid_indices) > 0
            loglog(dt_vals(valid_indices), err_vals(valid_indices), ...
                [marker style], 'Color', color, 'LineWidth', 2, 'MarkerSize', 6, ...
                'DisplayName', [integrator_names{i} ' (' integrator_types{i} ')']);
            hold on;
        end
    end

    % Add reference lines for theoretical orders
    dt_ref = logspace(log10(0.001), log10(0.1), 50);
    for order = 1:4
        ref_slope = 0.01 * dt_ref.^order;
        loglog(dt_ref, ref_slope, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
        text(dt_ref(25), ref_slope(25)*1.5, sprintf('%d', order), ...
            'FontSize', 8, 'HorizontalAlignment', 'center');
    end

    xlabel('Time Step Size (dt)');
    ylabel('Global Error at t = 2');
    title('Convergence Analysis: All Method Types');
    legend('Location', 'southeast', 'FontSize', 8);
    grid on;
    set(gca, 'FontSize', 10);

    % Separate plots for each method type
    method_types = {'Implicit', 'Explicit', 'IMEX', 'Splitting'};
    colors_by_type = {colors_implicit, colors_explicit, colors_imex, colors_splitting};

    for type_idx = 1:4
        mdemat.utils.visual.createFigure(name="Convergence: "+string(method_types{type_idx}),makeCurrent=true);

        type_name = method_types{type_idx};
        type_indices = find(strcmp(integrator_types, type_name));

        if isempty(type_indices)
            continue;
        end

        colors = colors_by_type{type_idx};

        color_idx = 1;
        for i = type_indices'
            dt_vals = dt_values_used{i};
            err_vals = errors{i};
            valid_indices = err_vals > 0 & ~isnan(err_vals) & ~isinf(err_vals);

            if sum(valid_indices) > 0
                % Different markers for different method types
                if strcmp(type_name, 'Splitting')
                    if contains(integrator_names{i}, 'LieTrotter')
                        marker_style = 'd--';
                    else
                        marker_style = 'd-';
                    end
                else
                    marker_style = 'o-';
                end

                loglog(dt_vals(valid_indices), err_vals(valid_indices), ...
                    marker_style, 'Color', colors(color_idx, :), 'LineWidth', 2, 'MarkerSize', 8, ...
                    'DisplayName', integrator_names{i});
                hold on;
            end
            color_idx = color_idx + 1;
        end

        % Add reference lines
        if strcmp(type_name, 'Explicit')
            dt_ref = logspace(log10(min(dt_explicit)),log10(max(dt_explicit)),4);
        elseif strcmp(type_name, 'Splitting')
            dt_ref = logspace(log10(min(dt_splitting)),log10(max(dt_splitting)),4);
        elseif strcmp(type_name, 'IMEX')
            dt_ref = logspace(log10(min(dt_imex)),log10(max(dt_imex)),4);
        else
            dt_ref = logspace(log10(min(dt_implicit)),log10(max(dt_implicit)),4);
        end

        max_order = 4;
        if strcmp(type_name, 'Splitting')
            max_order = 2; % Focus on orders 1 and 2 for splitting
        end

        for order = 1:max_order
            ref_slope = 0.01 * dt_ref.^order;
            loglog(dt_ref, ref_slope, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
        end

        xlabel('Time Step Size (dt)');
        ylabel('Global Error');
        title([type_name ' Methods']);
        legend('Location', 'southeast', 'FontSize', 8);
        grid on;
        set(gca, 'FontSize', 10);
    end

    % Additional figure for splitting method detailed comparison
    mdemat.utils.visual.createFigure(name='Splitting Methods Convergence',makeCurrent=true);
    splitting_indices = find(strcmp(integrator_types, 'Splitting'));

    if ~isempty(splitting_indices)
        color_idx = 1;
        for i = splitting_indices'
            dt_vals = dt_values_used{i};
            err_vals = errors{i};
            valid_indices = err_vals > 0 & ~isnan(err_vals) & ~isinf(err_vals);

            if sum(valid_indices) > 0
                % Different line styles for Lie-Trotter vs Strang
                if contains(integrator_names{i}, 'LieTrotter')
                    style = 'd--';
                    lwidth = 2;
                else
                    style = 'd-';
                    lwidth = 3;
                end

                loglog(dt_vals(valid_indices), err_vals(valid_indices), ...
                    style, 'Color', colors_splitting(color_idx, :), 'LineWidth', lwidth, 'MarkerSize', 10, ...
                    'DisplayName', integrator_names{i});
                hold on;
            end
            color_idx = color_idx + 1;
        end

        % Reference lines for order 1 and 2
        dt_ref = logspace(log10(min(dt_splitting)),log10(max(dt_splitting)),4);
        ref1 = 0.01 * dt_ref.^1;
        ref2 = 0.01 * dt_ref.^2;
        loglog(dt_ref, ref1, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
        loglog(dt_ref, ref2, '--k', 'LineWidth', 1, 'HandleVisibility', 'off');
        text(dt_ref(2), ref1(2)*2, '1', 'FontSize', 10, 'HorizontalAlignment', 'center');
        text(dt_ref(2), ref2(2)*0.5, '2', 'FontSize', 10, 'HorizontalAlignment', 'center');

        xlabel('Time Step Size (dt)');
        ylabel('Global Error');
        title('Splitting Methods Detail');
        legend('Location', 'southeast', 'FontSize', 10);
        grid on;
        set(gca, 'FontSize', 10);
    else
        text(0.5, 0.5, 'No Splitting Methods', 'HorizontalAlignment', 'center');
        title('Splitting Methods Detail');
    end

    %% Detailed analysis table by method type
    printLine('\n=== DETAILED CONVERGENCE ANALYSIS BY TYPE ===\n');

    for type_idx = 1:4
        if type_idx <= 3
            type_name = method_types{type_idx};
        else
            type_name = 'Splitting';
        end

        type_indices = find(strcmp(integrator_types, type_name));

        if isempty(type_indices)
            continue;
        end

        printLine('\n--- %s METHODS ---\n', upper(type_name));

        % Find common step size range for this type
        if strcmp(type_name, 'Explicit')
            common_dt = dt_explicit;
        elseif strcmp(type_name, 'Splitting')
            common_dt = dt_splitting;
        elseif strcmp(type_name, 'IMEX')
            common_dt = dt_imex;
        else
            common_dt = dt_implicit;
        end

        printLine('%-15s', 'dt');
        for i = type_indices'
            printLine(' | %-12s', integrator_names{i});
        end
        printLine('\n');
        printLine('%s\n', repmat('-', 1, 15 + 15 * length(type_indices)));

        for j = 1:length(common_dt)
            printLine('%-15.6f', common_dt(j));
            for i = type_indices'
                err_val = errors{i}(j);
                if err_val > 0 && ~isnan(err_val) && ~isinf(err_val)
                    printLine(' | %12.2e', err_val);
                else
                    printLine(' | %12s', 'N/A');
                end
            end
            printLine('\n');
        end

        % Convergence rates for this type
        printLine('\nConvergence rates (consecutive step ratios):\n');
        printLine('%-15s', 'dt ratio');
        for i = type_indices'
            printLine(' | %-12s', integrator_names{i});
        end
        printLine('\n');
        printLine('%s\n', repmat('-', 1, 15 + 15 * length(type_indices)));

        for j = 2:length(common_dt)
            dt_ratio = common_dt(j-1) / common_dt(j);
            printLine('%-15.1f', dt_ratio);

            for i = type_indices'
                err_prev = errors{i}(j-1);
                err_curr = errors{i}(j);

                if err_prev > 0 && err_curr > 0 && ~isnan(err_prev) && ~isnan(err_curr)
                    rate = log(err_prev / err_curr) / log(dt_ratio);
                    printLine(' | %12.2f', rate);
                else
                    printLine(' | %12s', 'N/A');
                end
            end
            printLine('\n');
        end
    end

    %% Summary comparison
    printLine('\n=== SUMMARY COMPARISON ===\n');
    printLine('Best performers by type (smallest error at finest resolution):\n\n');

    for type_idx = 1:4
        if type_idx <= 3
            type_name = method_types{type_idx};
        else
            type_name = 'Splitting';
        end

        type_indices = find(strcmp(integrator_types, type_name));

        if isempty(type_indices)
            continue;
        end

        % Find best method in this category
        min_error = inf;
        best_idx = 0;

        for i = type_indices'
            final_error = errors{i}(end);
            if final_error > 0 && final_error < min_error
                min_error = final_error;
                best_idx = i;
            end
        end

        if best_idx > 0
            printLine('%s methods: %s (error: %.2e)\n', ...
                type_name, integrator_names{best_idx}, min_error);
        else
            printLine('%s methods: No valid results\n', type_name);
        end
    end

    printLine('\nNote: Different step size ranges were used due to stability constraints.\n');
    printLine('Explicit methods required much smaller time steps for the stiff problem.\n');
    printLine('Splitting methods use operator splitting: [Linear part] + [Source part].\n');
end

result = struct('schemaVersion', 1, 'names', {integrator_names}, ...
    'types', {integrator_types}, 'timeSteps', {dt_values_used}, 'errors', {errors}, ...
    'observedOrders', observed_orders, 'failures', {failures}, 'finalTime', final_time);

assessmentTables = struct();
for method = 1:n_methods
    timeSteps = dt_values_used{method}(:);
    measured = errors{method}(:);
    localOrder = NaN(size(measured));
    defined = false(size(measured));
    failureText = strings(size(measured));
    for level = 1:numel(measured)
        if ~isempty(failures{method}{level}), failureText(level) = string(failures{method}{level}); end
        if level > 1 && all(isfinite(measured(level-1:level)) & measured(level-1:level) > 0)
            rate = mdemat.utils.analyze.convergenceRates( ...
                timeSteps(level-1:level), measured(level-1:level));
            localOrder(level) = rate.LocalRates;
            defined(level) = rate.Defined;
        end
    end
    name = sprintf('Method_%03d', method);
    assessmentTables.(name) = table(timeSteps, measured, localOrder, defined, ...
        isfinite(localOrder), failureText, 'VariableNames', ...
        {'TimeStep', 'AbsoluteError', 'LocalOrder', 'OrderDefined', 'OrderFinite', 'Failure'});
    assessmentTables.(name).Properties.UserData = struct('Field', 'u', ...
        'Comparison', 'exact', 'Reference', 'exp(-t)', 'Time', final_time, ...
        'Method', integrator_names{method}, 'Type', integrator_types{method}, ...
        'TheoreticalOrder', all_integrators{method}.Order, ...
        'FittedOrder', observed_orders(method), 'FitScope', ...
        'Least-squares log slope over up to the final four positive finite observations', ...
        'ErrorColumns',{{'AbsoluteError'}},'PlotXAxis','TimeStep','PlotScale','loglog');
end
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
result.ResearchStudy = struct('Lambda',lambda,'FinalTime',final_time,'ImplicitSteps',dt_implicit,'ExplicitSteps',dt_explicit,'ImexSteps',dt_imex,'SplittingSteps',dt_splitting);

% The outer contract is identical for every example; method data remain explicit.
if options.plot
    mdematstudy.styleMethodFigures(setdiff(findall(groot,'Type','figure'),originalFigures), ...
        string(integrator_names),convergence=true);
end
result.StudyElapsedSeconds = toc(studyClock);
raw=result;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","protheroRobinsonConvergenceStudy","notApplicable", ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
result.Details.Options=optionInfo;
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end
