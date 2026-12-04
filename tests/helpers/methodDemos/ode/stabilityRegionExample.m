function result = stabilityRegionExample(options)
%% stabilityRegionExamples.m
% Analyze and visualize stability regions for all integrator types
%
% Tests A-stability using the Dahlquist test equation: du/dt = λu
% A method is A-stable if |R(z)| ≤ 1 for all z with Re(z) ≤ 0
% where R(z) is the stability function and z = λ*dt
% Includes explicit, implicit, and IMEX integrators.

arguments
    options.research (1,1) struct = struct()
    options.smoke (1, 1) logical = false
    options.plot (1, 1) logical = false
    options.verbose (1, 1) logical = false
    options.outputDirectory (1, 1) string = ""
    options.overwrite (1, 1) logical = false
end
study=resolveOdeStudy(options,struct('GridPoints',200,'FinalTime',5,'TestStep',0.5));
originalFigure=get(groot,'CurrentFigure');
originalFigures=findall(groot,'Type','figure');
figureGuard=onCleanup(@() restoreCurrentFigure(originalFigure));
if options.smoke
    options.plot = false;
    options.verbose = false;
    options.outputDirectory = "";
end
printLine = @(varargin) printMessage(options.verbose, varargin{:});
runtimeSettings = struct('Level', double(options.verbose), 'UpdateInterval', 0.5, ...
    'MemoryInterval', 2, 'MemoryEnabled', true, 'Callback', [], 'File', 1, 'Style', "lines");
studyClock = tic;
% Grid sampling is diagnostic, not a proof of A-stability. R for BDF2 is
% the largest modulus of both characteristic roots, not a one-step RK map.

%% Setup for stability analysis
printLine('=== STABILITY REGION ANALYSIS ===\n\n');

% Complex plane grid
gridPoints = study.GridPoints;
if options.smoke, gridPoints = 21; end
lambda_real = linspace(-8, 2, gridPoints);
lambda_imag = linspace(-5, 5, gridPoints);
[LR, LI] = meshgrid(lambda_real, lambda_imag);
Z = LR + 1i * LI;

%% Define integrators to analyze
final_time = study.FinalTime;
if options.smoke, final_time = 1; end
% Implicit integrators
implicit_integrators = {
    mdemat.common.dae.structured.BeIntegrator(final_time)
    mdemat.common.dae.structured.Bdf2Integrator(final_time)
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

% IMEX integrators (for A-stability, we consider their implicit part)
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

%% Compute stability functions
R = cell(n_methods, 1);
scanTracker = mdemat.custom.execution.runtimeReport(runtimeSettings, scheme=string(mfilename));

for index = 1:n_methods
    scanTracker.phase('Analysis', true);
    method = all_integrators{index};
    if isa(method, 'mdemat.common.dae.structured.BeIntegrator')
        R{index} = 1./(1-Z);
    elseif isa(method, 'mdemat.common.dae.structured.FeIntegrator')
        R{index} = 1+Z;
    elseif isa(method, 'mdemat.common.dae.structured.Bdf2Integrator')
        % (3-2z)*r^2-4*r+1=0. Both roots are part of the stability test.
        denominator = 3-2*Z;
        first = (2+sqrt(1+2*Z))./denominator;
        second = (2-sqrt(1+2*Z))./denominator;
        R{index} = max(abs(first), abs(second));
        R{index}(denominator == 0) = Inf;
    else
        if isa(method, 'mdemat.common.dae.structured.ImexrkIntegrator')
            matrix = method.AI; weights = method.bI;
        else
            matrix = method.A; weights = method.b;
        end
        R{index} = arrayfun(@(z) rungeKuttaAmplification(z, matrix, weights), Z);
    end
end
scanReport = scanTracker.finish('COMPLETED');
left_half_plane = LR <= 0;
is_A_stable = cellfun(@(value) all(abs(value(left_half_plane)) <= 1+64*eps), R);
method_types = {'Implicit', 'Explicit', 'IMEX'};

if options.plot
%% Plot stability regions

% Define colors for different types
colors_implicit = lines(length(implicit_integrators));
colors_explicit = autumn(length(explicit_integrators));
colors_imex = spring(length(imex_integrators));

% Plot all stability regions
% Check A-stability for all methods
is_A_stable = false(n_methods, 1);
left_half_plane = (LR <= 0);

for i = 1:n_methods
    mdemat.utils.visual.createFigure(name="Stability: "+string(integrator_names{i}),makeCurrent=true);

    % Compute magnitude of stability function
    R_mag = abs(R{i});

    % Plot stability region (where |R(z)| ≤ 1)
    contourf(LR, LI, R_mag, [0:0.1:1, 1.5:0.5:5], 'ShowText', 'off');
    hold on;

    % Highlight the stability boundary |R(z)| = 1
    contour(LR, LI, R_mag, [1, 1], 'k-', 'LineWidth', 3);

    % Highlight left half-plane (where A-stability is required)
    fill([-8, 0, 0, -8], [-5, -5, 5, 5], 'white', 'FaceAlpha', 0.1, ...
        'EdgeColor', 'red', 'LineWidth', 2, 'LineStyle', '--');

    % Color scheme: stable region in blue, unstable in red
    colormap(flipud(hot));
    colorbar;
    clim([0, 3]);

    xlabel('Re(λ·dt)');
    ylabel('Im(λ·dt)');
    title(sprintf('%s (%s)', integrator_names{i}, integrator_types{i}));
    grid on;
    axis equal;
    xlim([-8, 2]);
    ylim([-5, 5]);

    % Check A-stability (only meaningful for implicit and IMEX methods)
    if strcmp(integrator_types{i}, 'Explicit')
        % Explicit methods are never A-stable
        is_A_stable(i) = false;
        text(-6, 4, 'GRID UNSTABLE', 'FontSize', 10, 'FontWeight', 'bold', ...
            'Color', 'red', 'BackgroundColor', 'white');
        text(-6, 3, '(Explicit)', 'FontSize', 8, ...
            'Color', 'red', 'BackgroundColor', 'white');
    else
        % Check A-stability for implicit and IMEX methods
        is_A_stable(i) = all(R_mag(left_half_plane) <= 1+64*eps);  % Small tolerance

        if is_A_stable(i)
            text(-6, 4, 'GRID STABLE', 'FontSize', 10, 'FontWeight', 'bold', ...
                'Color', 'green', 'BackgroundColor', 'white');
        else
            text(-6, 4, 'GRID UNSTABLE', 'FontSize', 10, 'FontWeight', 'bold', ...
                'Color', 'red', 'BackgroundColor', 'white');
        end
    end

    % Print result
    if strcmp(integrator_types{i}, 'Explicit')
        printLine('%s (%s): Not A-stable (explicit method)\n', ...
            integrator_names{i}, integrator_types{i});
    else
        stability_str = is_A_stable(i);
        if stability_str
            result_str = "bounded on sampled left half-plane";
        else
            result_str = "not bounded on sampled left half-plane";
        end
        printLine('%s (%s): %s\n', ...
            integrator_names{i}, integrator_types{i}, result_str);
    end
end

%% Stability region comparison by method type

method_types = {'Implicit', 'Explicit', 'IMEX'};
colors_by_type = {colors_implicit, colors_explicit, colors_imex};

for type_idx = 1:3
    mdemat.utils.visual.createFigure(name="Stability Boundaries: "+string(method_types{type_idx}),makeCurrent=true);

    type_name = method_types{type_idx};
    type_indices = find(strcmp(integrator_types, type_name));
    colors = colors_by_type{type_idx};

    if isempty(type_indices)
        continue;
    end

    % Plot multiple stability boundaries on same plot
    color_idx = 1;
    for i = type_indices'
        R_mag = abs(R{i});
        contour(LR, LI, R_mag, [1, 1], '-', 'Color', colors(color_idx, :), ...
            'LineWidth', 2, 'DisplayName', integrator_names{i});
        hold on;
        color_idx = color_idx + 1;
    end

    % Highlight left half-plane
    fill([-8, 0, 0, -8], [-5, -5, 5, 5], 'white', 'FaceAlpha', 0.1, ...
        'EdgeColor', 'red', 'LineWidth', 2, 'LineStyle', '--', ...
        'DisplayName', 'Left half-plane');

    xlabel('Re(λ·dt)');
    ylabel('Im(λ·dt)');
    title([type_name ' Methods - Stability Boundaries']);
    legend('Location', 'eastoutside', 'FontSize', 8);
    grid on;
    axis equal;
    xlim([-8, 2]);
    ylim([-5, 5]);

    % Add text about A-stability for this type
    if strcmp(type_name, 'Explicit')
        text(-6, 4, 'Explicit methods:', 'FontSize', 10, 'FontWeight', 'bold', ...
            'BackgroundColor', 'white');
        text(-6, 3.5, 'Never A-stable', 'FontSize', 9, ...
            'BackgroundColor', 'white');
        text(-6, 3, 'Stability limited', 'FontSize', 9, ...
            'BackgroundColor', 'white');
    else
        % Count A-stable methods in this type
        type_a_stable = sum(is_A_stable(type_indices));
        text(-6, 4, sprintf('%d/%d bounded on sampled region', type_a_stable, length(type_indices)), ...
            'FontSize', 10, 'FontWeight', 'bold', 'BackgroundColor', 'white');
    end
end

end

%% Practical stability test with Dahlquist equation
printLine('\n=== PRACTICAL STABILITY TEST ===\n\n');

% Test parameters
lambda_test = -10;  % Stiff parameter
dt_test = study.TestStep;      % Large time step to test stability
u0 = 1;

% Exact solution: u(t) = exp(λt)
exact_solution = @(t) exp(lambda_test * t);

printLine('Testing with λ = %g, dt = %g\n', lambda_test, dt_test);
printLine('Theoretical z = λ·dt = %g\n\n', lambda_test * dt_test);

% Test with subset of methods (representative from each type)
test_indices = [1, 3, 5, 7, 9, 10];  % Be, Sdirk2, Fe, Rk4, Ars111, Ars222
test_integrators = all_integrators(test_indices);
test_names = integrator_names(test_indices);
test_types = integrator_types(test_indices);

% Plot practical test results
colors_test = lines(length(test_integrators));
n_steps = ceil(final_time / dt_test);
t_values = min((0:n_steps)*dt_test,final_time);

% Storage for numerical solutions
U_solutions = zeros(length(test_integrators), n_steps + 1);
runtimeReports = cell(length(test_integrators), 1);

% Solution evolution plot
if options.plot, mdemat.utils.visual.createFigure(name='Dahlquist Solution Evolution',makeCurrent=true); end
for i = 1:length(test_integrators)
    integrator = test_integrators{i};

    % Initialize
    integrator.update(u0);

    % Store initial condition
    U_solutions(i, 1) = u0;

    % Time stepping
    stable = true;
    tracker = mdemat.custom.execution.runtimeReport(runtimeSettings, ...
        initialTime=0, finalTime=final_time, scheme=string(mfilename), integrator=class(integrator));
    tracker.phase('Integration', true);
    try
        for k = 1:n_steps
            integrator.setTimeStep(dt=dt_test);

            % Call appropriate step method based on integrator type
            if strcmp(test_types{i}, 'Implicit')
                U_new = integrator.step(L=lambda_test, S=[], M=[]);
            elseif strcmp(test_types{i}, 'Explicit')
                % For explicit methods, treat λu as nonlinear term
                U_new = integrator.step(L=[], F=@(u) lambda_test*u, S=[], M=[]);
            else % IMEX
                U_new = integrator.step(L=lambda_test, F=[], S=[], M=[]);
            end

            integrator.update(U_new);
            integrator.advance();
            tracker.accepted(k, integrator.Time.Now);
            U_solutions(i, k + 1) = U_new;

            % Check for instability
            if abs(U_new) > 1e10
                stable = false;
                U_solutions(i, k+1:end) = NaN;
                break;
            end
        end
    catch failure
        tracker.finish('FAILED', failure.identifier, failure.message);
        rethrow(failure);
    end
    if stable
        runtimeReports{i} = tracker.finish('COMPLETED');
    else
        runtimeReports{i} = tracker.finish('FAILED', 'mdemat:examples:StabilityLimit', ...
            'The deliberately unstable method exceeded the finite-horizon safety threshold.');
    end

    % Plot solution
    valid_indices = ~isnan(U_solutions(i, :));
    if options.plot && any(valid_indices)
        semilogy(t_values(valid_indices), abs(U_solutions(i, valid_indices)), ...
            '-', 'Color', colors_test(i, :), 'LineWidth', 2, ...
            'DisplayName', [test_names{i} ' (' test_types{i} ')']);
        hold on;
    end

    % Report stability
    final_value = U_solutions(i, end);
    exact_final = exact_solution(final_time);

    printLine('%s (%s):\n', test_names{i}, test_types{i});
    if stable && ~isnan(final_value)
        printLine('  Final value: %.2e (exact: %.2e)\n', final_value, exact_final);
        printLine('  Stable: Yes\n');
        printLine('  Error: %.2e\n\n', abs(final_value - exact_final));
    else
        printLine('  Unstable (solution blew up)\n\n');
    end
end

if options.plot
    % Add exact solution
    U_exact = exact_solution(t_values);
    semilogy(t_values, abs(U_exact), 'k--', 'LineWidth', 2, 'DisplayName', 'Exact');

    xlabel('Time');
    ylabel('|u(t)|');
    title('Dahlquist Test: Solution Evolution');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % Error evolution plot
    mdemat.utils.visual.createFigure(name='Dahlquist Error Evolution',makeCurrent=true);
    for i = 1:length(test_integrators)
        U_exact_vals = exact_solution(t_values);
        error = abs(U_solutions(i, :) - U_exact_vals);

        valid_indices = ~isnan(error) & error > 0;
        if any(valid_indices)
            semilogy(t_values(valid_indices), error(valid_indices), ...
                '-', 'Color', colors_test(i, :), 'LineWidth', 2, ...
                'DisplayName', [test_names{i} ' (' test_types{i} ')']);
            hold on;
        end
    end

    xlabel('Time');
    ylabel('Absolute Error');
    title('Error Evolution');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    % Stability summary by method type
    mdemat.utils.visual.createFigure(name='Dahlquist Stability by Type',makeCurrent=true);
    type_stability = zeros(3, 1);  % [Implicit, Explicit, IMEX]
    type_counts = zeros(3, 1);

    for i = 1:length(test_integrators)
        if strcmp(test_types{i}, 'Implicit')
            type_idx = 1;
        elseif strcmp(test_types{i}, 'Explicit')
            type_idx = 2;
        else
            type_idx = 3;
        end

        type_counts(type_idx) = type_counts(type_idx) + 1;

        final_value = U_solutions(i, end);
        if ~isnan(final_value) && abs(final_value) < 1e10
            type_stability(type_idx) = type_stability(type_idx) + 1;
        end
    end

    type_names = {'Implicit', 'Explicit', 'IMEX'};
    bar_colors = [0.3, 0.6, 0.9; 0.9, 0.6, 0.3; 0.6, 0.9, 0.3];

    bar_handle = bar(1:3, type_stability, 'FaceColor', 'flat');
    bar_handle.CData = bar_colors;

    set(gca, 'XTick', 1:3);
    set(gca, 'XTickLabel', type_names);
    ylabel('Number of Stable Methods');
    title('Stability by Method Type');
    grid on;

    % Add text annotations
    for i = 1:3
        if type_counts(i) > 0
            text(i, type_stability(i) + 0.1, sprintf('%d/%d', type_stability(i), type_counts(i)), ...
                'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
    end

    % Theoretical vs practical stability comparison
    mdemat.utils.visual.createFigure(name='Stability Grid and Finite Trajectory',makeCurrent=true);
    theoretical_stable = is_A_stable(test_indices);
    practical_stable = ~isnan(U_solutions(:, end)) & abs(U_solutions(:, end)) < 1e10;

    % Create scatter plot
    for i = 1:length(test_integrators)
        if strcmp(test_types{i}, 'Implicit')
            color = [0.3, 0.6, 0.9];
            marker = 'o';
        elseif strcmp(test_types{i}, 'Explicit')
            color = [0.9, 0.6, 0.3];
            marker = 's';
        else
            color = [0.6, 0.9, 0.3];
            marker = '^';
        end

        scatter(theoretical_stable(i), practical_stable(i), 100, color, ...
            marker, 'filled', 'DisplayName', [test_names{i} ' (' test_types{i} ')']);
        hold on;
    end

    set(gca, 'XTick', [0, 1]);
    set(gca, 'XTickLabel', {'Unbounded samples', 'Bounded samples'});
    set(gca, 'YTick', [0, 1]);
    set(gca, 'YTickLabel', {'Unstable', 'Stable'});
    xlabel('Sampled left-plane stability');
    ylabel('Practical Stability (λdt = -5)');
    title('Grid vs finite-horizon trajectory');
    legend('Location', 'best', 'FontSize', 8);
    grid on;

    %% Summary analysis
    printLine('=== STABILITY ANALYSIS SUMMARY ===\n\n');

    printLine('Sampled-grid analysis (not an A-stability proof):\n');
    for type_idx = 1:3
        type_name = method_types{type_idx};
        type_indices = find(strcmp(integrator_types, type_name));

        if isempty(type_indices)
            continue;
        end

        if strcmp(type_name, 'Explicit')
            printLine('%s methods: Never A-stable (inherent limitation)\n', type_name);
        else
            n_a_stable = sum(is_A_stable(type_indices));
            n_total = length(type_indices);
            printLine('%s methods: %d/%d pass the sampled grid\n', type_name, n_a_stable, n_total);

            % List which ones pass the sampled grid
            a_stable_indices = type_indices(is_A_stable(type_indices));
            if ~isempty(a_stable_indices)
                printLine('  Stable on sampled grid: ');
                for i = 1:length(a_stable_indices)
                    printLine('%s', integrator_names{a_stable_indices(i)});
                    if i < length(a_stable_indices)
                        printLine(', ');
                    end
                end
                printLine('\n');
            end
        end
    end

    printLine('\nPractical stability test (λdt = %g):\n', lambda_test * dt_test);
    printLine('Results show whether methods can handle large time steps for stiff problems.\n');
    printLine('Finite-horizon boundedness and the sampled root criterion are distinct diagnostics.\n');

    % Compare theoretical and practical results
    printLine('\nGrid vs finite-horizon trajectory correlation:\n');
    correlation_correct = 0;
    for i = 1:length(test_integrators)
        theoretical = is_A_stable(test_indices(i));
        practical = ~isnan(U_solutions(i, end)) && abs(U_solutions(i, end)) < 1e10;

        if (theoretical && practical) || (~theoretical && ~practical)
            correlation_correct = correlation_correct + 1;
        end
    end

    printLine('Grid/finite-horizon criterion agreements: %d/%d\n', ...
        correlation_correct, length(test_integrators));

    printLine('\nNote: Explicit methods are inherently limited by stability constraints.\n');
    printLine('      For stiff problems, implicit or IMEX methods are preferred.\n');
end

result = struct('schemaVersion', 1, 'names', {integrator_names}, ...
    'types', {integrator_types}, 'z', Z, 'amplification', {R}, ...
    'sampledLeftHalfPlaneStable', is_A_stable, 'testNames', {test_names}, ...
    'times', t_values, 'solutions', U_solutions, 'lambda', lambda_test, ...
    'rootCriterion', 'BDF2 uses both characteristic roots; RK uses its actual tableau.');

% Preserve actual stability diagnostics without labeling the finite grid as an A-stability proof.
assessmentTables = struct();
assessmentTables.SampledStability = table(string(integrator_names(:)), ...
    string(integrator_types(:)), is_A_stable(:), 'VariableNames', ...
    {'Method', 'Type', 'BoundedOnSampledLeftHalfPlane'});
assessmentTables.SampledStability.Properties.UserData = struct( ...
    'Criterion', result.rootCriterion, 'Scope', 'Finite complex grid, not proof of A-stability', ...
    'RealSamples', lambda_real, 'ImaginarySamples', lambda_imag);
finalValues = U_solutions(:, end);
completed = cellfun(@(r) strcmp(r.Status, 'COMPLETED'), runtimeReports);
endTimes = cellfun(@(r) r.Time, runtimeReports);
assessmentTables.PracticalTrajectory = table(string(test_names(:)), string(test_types(:)), ...
    finalValues, abs(finalValues-exact_solution(final_time)), completed, endTimes, ...
    'VariableNames', {'Method', 'Type', 'FinalValue', 'AbsoluteError', 'CompletedHorizon', 'AcceptedTime'});
assessmentTables.PracticalTrajectory.Properties.UserData = struct('Field', 'u', ...
    'Comparison', 'exact', 'Reference', 'exp(lambda*t)', 'Lambda', lambda_test, ...
    'RequestedFinalTime', final_time, 'TimeStep', dt_test, ...
    'Interpretation', 'Deliberately unstable methods retain failure status and NaN terminal errors');
result.GridRuntimeReport = scanReport;
result.RuntimeReports = runtimeReports;
result.Tables = assessmentTables;
result.ExportManifest = struct('Status', 'DISABLED', 'Reason', 'No outputDirectory requested, or smoke=true.');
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
result.ResearchStudy = struct('GridPoints',gridPoints,'FinalTime',final_time,'TestStep',dt_test);
result.StudyElapsedSeconds = toc(studyClock);

% The outer contract is identical for every example; method data remain explicit.
raw=result;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","stabilityRegionExample","notApplicable", ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
end

function value = rungeKuttaAmplification(z, matrix, weights)
% R(z)=1+z*b*(I-z*A)^(-1)*1, using the actual registered method tableau.
    lhs = eye(size(matrix))-z*matrix;
    if rcond(lhs) < eps
        value = Inf;
    else
        value = 1+z*(weights*(lhs\ones(size(matrix, 1), 1)));
    end
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end
