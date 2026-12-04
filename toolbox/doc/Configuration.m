%% Public example options and personal presets
% Each example has one set of typed named options. Its adjacent
% <entry>.options.json supplies default data, read by CLI and GUI alike.
% There is no public research.config/research.study record. Resolve:
%
%   adjacent defaults < personal configFile < explicit named options
%
% Missing fields inherit. Explicit values remain explicit even when equal to
% a default; [] overrides a file value only where that declaration permits
% empty data. Resolve independent controls before deriving geometry, initial
% conditions, forcing, exact solutions or the internal Scheme configuration.
%
%   root = mdemat.utils.environment.toolboxRoot();
%   addpath(fullfile(root,'examples','parabolic'));
%   file = string(tempname) + ".json";
%   preset = struct('method',"h1",'degree',2,'resolution',24, ...
%       'finalTime',.2,'dt',.01);
%   mdemat.application.experiment.writeOptions(file,preset);
%   result = heatExample(configFile=file,method="fdm",degree=[]);
%   provenance = result.Details.Options;
%
% FDM above overrides the file's H1, even though it equals the source default.
% The explicit empty degree clears the incompatible FEM setting. Unknown
% keys, invalid types/shapes and known incompatible combinations fail before
% computation; the actual mathematical owner validates further constraints.
% dt/CFL is owner-specific: conservation-law CFL proposals are capped by dt;
% legacy MolScheme uses a supplied dt in preference to its CFL estimate.
%
% A configFile is a plain JSON object, or an OPTION-only .txt/.cfg file:
%
%   OPTION=method="h1"
%   OPTION=degree=2
%   OPTION=finalTime=0.2
%
% Text data uses the restricted readConfig literal/arithmetic parser. JSON
% does not evaluate MATLAB expressions. Public presets cannot contain path
% directives, callbacks, class constructors, validators or nested file loads.
% The file must not exceed 1 MiB. Native CLI method/observer objects remain
% available where explicitly declared, and are not serialized as presets.
%
% File-supplied outputDirectory/outputFile/inputDir/outputDir/referenceFile
% paths are relative to that file. Explicit relative paths use the caller's
% cwd. configFile resolves from the caller's cwd and records a canonical path.
% Details.Options records entry/default/file SHA-256, source defaults,
% effective options, explicit/file keys and origins. The numerical owner may
% additionally record a mathematically necessary automatic choice there.
%
% Use writeOptions/formatOptionsJSON for supported structured data instead
% of flattening rectangular cells or encoding positive infinity as null:
%
%   preset = struct();
%   preset.operatorA = {"","right";"left",""};
%   text = mdemat.application.experiment.formatOptionsJSON(preset);
%
% The exact JSON string "Inf" denotes positive infinity only for a numeric
% declaration that allows that limit, such as collisionless tau0Levels.
% NaN, negative infinity and executable objects are not JSON preset values.
%
%% Concrete problem and workflow selection
% Choose an equation, spatial dimension and study type, then its workflow. The selected
% workflow owns its options/defaults and is the actual saved/run entrypoint.
% Spatial method and time integrator are algorithm options within that
% workflow; changing a method does not create another problem card.
% Boundaries and initial/source data are inputs within the same equation.
% Steady elliptic workflows have no dt/finalTime/observation-time controls.
% Evolution examples use plotInterval for 0, Delta t, ..., T (including T),
% or plotTimes for explicit nodes; nonempty values are mutually exclusive.
% Both empty select continuous preview. Observation does not alter time steps.
% Common short help is inherited from parameterInfo; owner text states
% genuinely different units, interval or basis/count conventions.
%
%% Workbench inheritance and export
% Typed grouped controls inherit file/default values until edited;
% edits and dedicated controls update the same explicit option record.
% Saved default JSON and personal-file edits refresh while idle; Refresh
% source applies them immediately. Explicit equal-default values and [] stay
% unchanged. Default-data updates do not require restarting algorithm classes.
% Incompatible source changes remain visible conflicts. Active source/default
% changes request safe-boundary cancellation. Personal-file identity is bound
% at queue/invocation; after invocation the file values are frozen, and later
% file edits require review before the next run instead of replacing them.
%
%   app = mdemat.experiments();
%   app.selectExample("heatExample");
%   app.enterExperiment();
%   app.setParameters(struct('configFile',file));
%   explicit = app.parameters(); % does not materialize inherited defaults
%   request = mdemat.application.experiment.validateRequest( ...
%       "heatExample",explicit);
%   effective = request.EffectiveParameters;
%
% Export options/app.exportOptions writes a reusable plain data preset:
% reviewed file values plus explicit options, excluding configFile and GUI
% execution settings. Output/reference destinations become absolute. Save
% session/app.saveConfiguration stores the selected example, explicit values,
% personal-file path, threads and display settings for Load session. It does
% not embed the personal file. Neither export resumes a solver checkpoint.
%
% All runs use ordinary numerical options. For bounded experiments, choose
% actual mesh sizes, time steps, horizons and scan vectors explicitly. plot
% and outputDirectory control rendering and persistence independently. There
% is no execution switch that silently overrides numerical inputs.
%
%% Model Config and foundational tools
% Public example options are converted to the existing model-owned Config.
% Config/Scheme retain their native API and accepted-state/checkpoint contracts;
% model authors do not need a second configuration abstraction.
%
% Config is a value map. Every declared key owns a Value/Validator pair;
% updates must be assigned back. The predicate is read-only and returns one
% logical scalar. No validator is represented by [].
%
%   cfg = mdemat.utils.environment.Config();
%   validStep = @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x > 0);
%   cfg = cfg.define("dt", [], validStep);
%   cfg = cfg.set("dt", 0.01);
%   values = cfg.toStruct();
%
% Definitions can contain deferred defaults. validate(keys) checks the
% requirements of a particular operation; it does not interpret [] as a
% universal missing value. update validates an entire scalar struct patch
% before returning a changed Config. Copying Config isolates entry changes;
% embedded handles retain normal MATLAB shallow sharing.
%
%   [patch, info] = mdemat.utils.environment.readConfig(configFile);
%   cfg = cfg.update(patch); % every patch key must already be declared
%
% readConfig does not execute MATLAB, register predicates or change path/cwd.
% It accepts OPTION=name=literal, quoted text, scalar arithmetic from a small
% mathematical allowlist, and rectangular arrays/cells. Use parentheses for
% arithmetic array entries containing spaces. Duplicate OPTION keys fail.
% MATLABPATH/SUBDIRS are source-relative descriptions in info.Paths, separate
% from values. info.File and info.Lines provide source diagnostics.
% This low-level reader can describe paths; public example configFile rejects
% nonempty path directives instead of applying them to the MATLAB process.
%
%% Scheme ownership
% Schemes compose Config. Known inputs use the model owner's predicate even
% when a caller supplies a different predicate in an explicit Config. A
% scalar struct supplies values for registered keys; an explicit Config may
% declare additional extension keys. Derived/resource names remain reserved.
%
%   cfg = mdemat.utils.environment.Config();
%   cfg = cfg.define("tFinal", 1);
%   cfg = cfg.define("experimentId", "trialA");
%   scheme = mdemat.custom.execution.OdeScheme(config=cfg);
%
% Construction freezes numerical bindings alongside the selected method.
% Later numerical changes require a new Scheme. Partial instances may keep
% deferred defaults for operations such as explicit restart; initialize must
% validate its own required keys. Config is a read-only plain value snapshot.
% Validators, model callbacks and observer handles are not persistence data.
%
% setObserver/getObserver control timer and visualizer resources separately.
% setObservation("plot", patch) and setObservation("analysis", patch) shallow
% merge explicit observation settings without changing numerical bindings.
% PointsPerDimension is a per-axis count; scalar zero disables sampling.
%
%% Scoped wall-clock timing
% Timer is the only timing handle. Records/find/snapshot return ordinary
% values: edits and later intervals do not change an earlier snapshot.
%
%   timer = mdemat.utils.analyze.Timer(verbose=false);
%   [~, interval] = timer.start(record="solve");
%   guard = onCleanup(@() timer.cancel(interval));
%   % Perform the operation here.
%   timer.stop(interval=interval);
%   clear guard
%   timing = timer.snapshot();
%
% Duration includes stopped intervals only. cancel discards its matching
% active interval; stale cleanup cannot stop newer work. Named durations
% accumulate, intervals are mutually exclusive, and report prints wall time
% in seconds. Reset clears durations and cancels active work with a warning.
%
%% Numerical identities and environment
% utils.base.hash uses the class, shape, sparse/complex flags and little-endian
% numeric bytes. Sparse entries include uint64 row/column coordinates in find
% order; real bytes precede imaginary bytes. This is exact representation
% identity, including signed zeros and NaN payloads, not numerical closeness.
% hex is lowercase char text; uint8/double are rows of digest byte values.
% Hashing requires a JVM; LinearSolver leaves diagnostic hashing disabled by
% default (recordHash=true opts in). Equality controls factorization reuse.
%
% toolboxRoot locates installed resources independently of cwd. projectRoot
% without arguments accepts only this function's source checkout layout;
% an explicit directory searches its ancestors. versionInfo validates trusted
% installed metadata. describe excludes personal/license information and only
% lists installed products on explicit request; inventory is not dependency
% or license-availability evidence.
