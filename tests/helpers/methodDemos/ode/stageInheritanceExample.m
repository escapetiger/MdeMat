function result = stageInheritanceExample(options)
%% stageInheritanceExample.m
% Demonstrate name-value equations and actual specialized method stages
%
% Problem: du/dt = λu + S(t), u(0) = 1
% where λ = -10 and S(t) = sin(t)
% Exact solution can be computed analytically
%
% This example shows:
% 1. Using the new name-value syntax for integrator step methods
% 2. Specializing a real backward Euler formula through protected computeStep
% 3. Keeping those actual method objects as specialized splitting factors
% Standalone fn callbacks may return an independent candidate. A callback
% must not recursively call the same owner public step; inherit a concrete
% method when wrapping or modifying its native numerical stages.


arguments
    options.research (1,1) struct = struct()
    options.smoke (1, 1) logical = false
    options.plot (1, 1) logical = false
    options.verbose (1, 1) logical = false
    options.outputDirectory (1, 1) string = ""
    options.overwrite (1, 1) logical = false
end
callerPath=path;teachingPath=onCleanup(@()path(callerPath));
addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'doc'));
study=resolveOdeStudy(options,struct('FinalTime',2,'StepSize',0.01,'CustomStep',0.005,'TimeSteps',[0.1,0.05,0.01,0.005]));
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
% Smoke bounds the original study and disables files, figures and text.
% An empty outputDirectory disables export; verbose=false suppresses reports.
% Tables, exact scientific metadata and segment reports are returned in result.

demoTracker = mdemat.custom.execution.runtimeReport(runtimeSettings, scheme=string(mfilename));
demoTracker.phase('Analysis', true);
try
    %% Problem Setup
    lambda = -10;            % Linear coefficient
    source_fcn = @(u, t) sin(t);  % Time-dependent source
    u0 = 1;                  % Initial condition
    final_time = study.FinalTime;
    dt = study.StepSize;
    assert(final_time>=max([dt,study.CustomStep,study.TimeSteps]), ...
        'mdemat:examples:ResearchStudy','FinalTime must include each requested one-step response.');

    % For splitting: decompose into λu and source term
    L_split = {lambda, []};
    F_split = {[], []};
    S_split = {[], source_fcn};
    M_split = {[], []};

    printLine('=== Demonstrating New ODE Integrator Interface ===\n\n');

    %% Example 1: Basic usage with new name-value syntax
    printLine('1. Basic usage with new name-value syntax:\n');

    % Create a simple implicit integrator
    integrator1 = mdemat.common.dae.structured.BeIntegrator(final_time);
    integrator1.reset();
    integrator1.add(u0);
    integrator1.setTimeStep(dt=dt);

    % Use new interface: explicit parameter names
    U_new = integrator1.step(L=lambda, F=[], S=source_fcn, M=[]);
    printLine('   BE step result: %.6f\n', U_new);

    %% Example 2: A specialized actual backward Euler method
    printLine('\n2. Custom method stage example:\n');

    % The owner encloses the inherited formula once; the protected method
    % adds observations without recursively entering the public step.
    specialized = methodexamples.LoggedBeIntegrator(final_time, "CustomPhysics", printLine);
    specialized.reset();
    specialized.add(u0);
    specialized.setTimeStep(dt=dt);
    U_custom = specialized.step(L=lambda, S=source_fcn, M=[]);
    printLine('   Custom step result: %.6f\n', U_custom);

    %% Example 3: Splitting methods with actual specialized factors
    printLine('\n3. Splitting with actual specialized factors:\n');

    % Create Strang integrator with BE factors
    factor1 = methodexamples.LoggedBeIntegrator(final_time, "Linear Factor", printLine);
    factor2 = methodexamples.LoggedBeIntegrator(final_time, "Source Factor", printLine);
    strang = mdemat.common.splitting.StrangIntegrator(factors={factor1, factor2});

    strang.reset();
    strang.add(u0);
    strang.setTimeStep(dt=dt);

    % Strang calls each actual protected formula at its own physical epoch.
    U_strang = strang.step(L=L_split, F=F_split, S=S_split, M=M_split);
    printLine('   Strang with custom factors: %.6f\n', U_strang);

    %% Example 4: Advanced usage with time override
    printLine('\n4. Advanced usage with custom time step:\n');

    % Create SDIRK integrator
    integrator2 = mdemat.common.dae.structured.Sdirk2Integrator(final_time);
    integrator2.reset();
    integrator2.add(u0);

    % Use different time step than integrator's timeline
    custom_dt = study.CustomStep;
    U_sdirk = integrator2.step(L=lambda, S=source_fcn, M=[], dt=custom_dt);
    printLine('   SDIRK2 with dt=%.3f: %.6f\n', custom_dt, U_sdirk);

    %% Example 5: Candidate one-step responses, not fixed-horizon convergence
    printLine('\n5. One-step response study using new interface:\n');

    integrators = {
        mdemat.common.dae.structured.BeIntegrator(final_time)
        mdemat.common.dae.structured.Sdirk2Integrator(final_time)
        mdemat.common.dae.structured.FeIntegrator(final_time)
    };

    integrator_names = {'BE', 'SDIRK2', 'FE'};
    dt_values = study.TimeSteps;
    if options.smoke, dt_values = [0.02, 0.01]; end
    one_step_values = zeros(numel(integrators), numel(dt_values));

    printLine('   Method    dt=0.1    dt=0.05   dt=0.01   dt=0.005\n');
    printLine('   ------    ------    -------   -------   --------\n');

    for i = 1:length(integrators)
        integrator = integrators{i};
        values = zeros(1, length(dt_values));

        for j = 1:length(dt_values)
            dt_test = dt_values(j);
            integrator.reset();
            integrator.add(u0);

            % Single step with custom dt
            if strcmp(integrator_names{i}, 'FE')
                % Explicit method
                U_result = integrator.step(L=[], F=lambda*u0 + source_fcn(u0, 0), S=[], M=[], dt=dt_test);
            else
                % Implicit method
                U_result = integrator.step(L=lambda, S=source_fcn, M=[], dt=dt_test);
            end
            values(j) = U_result;
        end

        printLine('   %-8s', integrator_names{i});
        one_step_values(i, :) = values;
        for j = 1:length(values)
            printLine(' %8.5f', values(j));
        end
        printLine('\n');
    end

    printLine('\n=== All examples completed ===\n');

catch failure
    demoTracker.finish('FAILED', failure.identifier, failure.message);
    rethrow(failure);
end
runtimeReports = {demoTracker.finish('COMPLETED')};

result = struct('schemaVersion', 1, 'basic', U_new, 'custom', U_custom, ...
    'strang', U_strang, 'sdirk', U_sdirk, 'stepSize', dt, ...
    'names', {integrator_names}, 'timeSteps', dt_values, 'values', one_step_values, ...
    'lambda', lambda);

% These are candidate one-step responses from t=0, not fixed-horizon convergence results.
methodNames = repelem(string(integrator_names(:)), numel(dt_values));
timeSteps = repmat(dt_values(:), numel(integrator_names), 1);
values = reshape(one_step_values.', [], 1);
exact = (u0+1/(lambda^2+1))*exp(lambda*timeSteps) ...
    -(lambda*sin(timeSteps)+cos(timeSteps))/(lambda^2+1);
assessmentTables = struct('OneStepResponses', table(methodNames, timeSteps, values, exact, ...
    abs(values-exact), 'VariableNames', {'Method', 'TimeStep', 'CandidateValue', 'ExactValue', 'AbsoluteError'}));
assessmentTables.OneStepResponses.Properties.UserData = struct('Field', 'u', ...
    'Comparison', 'exact', 'InitialTime', 0, 'Lambda', lambda, ...
    'Equation', 'du/dt=lambda*u+sin(t)', 'Scope', ...
    'Candidate one-step response before update/advance; not global convergence');
if options.plot
    figureHandle=mdemat.utils.visual.createFigure(name='Candidate one-step responses',makeCurrent=true);
    axesHandle=axes('Parent',figureHandle);
    hold(axesHandle,'on');
    for method=1:numel(integrator_names)
        rows=strcmp(assessmentTables.OneStepResponses.Method,integrator_names{method});
        semilogx(axesHandle,timeSteps(rows),abs(values(rows)-exact(rows)),'-o', ...
            'DisplayName',integrator_names{method});
    end
    xlabel(axesHandle,'One-step size');ylabel(axesHandle,'Absolute one-step error');
    title(axesHandle,'Candidate one-step responses; not global convergence');
    legend(axesHandle,'Location','best');grid(axesHandle,'on');
end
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
result.ResearchStudy = struct('FinalTime',final_time,'StepSize',dt,'CustomStep',custom_dt,'TimeSteps',dt_values);
result.StudyElapsedSeconds = toc(studyClock);


%% Helper Functions


% The outer contract is identical for every example; method data remain explicit.
raw=result;
solution=[];if isfield(raw,'solutions'),solution=raw.solutions;end
result=mdemat.common.execution.exampleResult("ode","stageInheritanceExample","notApplicable", ...
    solution=solution,tables=raw.Tables,manifest=raw.ExportManifest, ...
    visualization=setdiff(findall(groot,'Type','figure'),originalFigures), ...
    report=struct('Runs',{raw.RuntimeReports},'Seconds',raw.StudyElapsedSeconds),details=rmfield(raw,{'schemaVersion','Tables','RuntimeReports','ExportManifest'}));
end

function printMessage(enabled, varargin)
if enabled, fprintf(varargin{:}); end
end
