# MdeMat Scientific Workbench

Internal release **1.0.0**. The English MATLAB GUI runs calculations in a reusable, independent MATLAB process. The verified environment is Windows MATLAB R2025b; Python, a browser, PCT and Web App Server are not required.

The workbench uses full-width **Experiment settings** and **Results & analysis** pages, with a persistent workflow navigator. Scientific plots remain independent Figures.

## Open a problem

From a source checkout:

```matlab
setupMdeMat
app = mdemat.experiments();
```

After installing the toolbox, call `mdemat.experiments()` directly. After updating shared classes or the package, close the old workbench and start in a **new MATLAB process**.

Choose a family first: ODE, Elliptic, Hyperbolic, Parabolic, Radiation or Plasma. Select its equation, **Spatial dimension** and **Study type**. Simulation, spatial accuracy, temporal accuracy, joint accuracy, boundary verification and timing are different studies; only supported combinations are offered. The **Experiment recipe** dropdown selects the actual numerical recipe. Boundary conditions are problem inputs, not separate equation cards. Entering a page or loading a sample does not run mathematics. Poisson, for example, offers FDM, continuous FEM and LDG where supported.

A workflow keeps its own defaults and physical data. Choosing a workflow does not run it. Returning to the current workflow preserves its draft; selecting a different workflow loads that workflow's defaults. The numerical entry ID remains available in the title, saved session and result provenance. Generic equation builders remain application APIs, not duplicate problem cards.

## Workflow, settings and results

Select a parameter category on the left, edit the full-width settings form, then switch to **Results & analysis**. The form and result controls retain their values when switching pages.

| Section | What belongs here |
|---|---|
| General | Output paths, overwrite permission, configuration files and saved sessions |
| Algorithm | Actual spatial/time methods, mesh type, random seed, resolution, basis degree, step size, CFL and existing filters |
| Physics | Domain, model coefficients, velocities, initial data and other declared physical parameters |
| Study | Final time, refinement sequences, parameter sweeps, comparison/reference controls and error-isolation settings |
| Display | Effective simulation interval, observation schedule, live plotting, frame rate and axis ranges |
| Advanced | Worker threads and rendering resources; other declared structured records and new source parameters |

Classification follows mathematical meaning. A physical coefficient belongs to Physics, a time-step size to Algorithm, and the end of the experiment to Study. Changing sections or searching preserves edits in the other sections.

All example inputs use one flat set of named `options`. Scalar enumerations use dropdowns; multi-selection enumerations use lists; logical flags use checkboxes. Finite numeric scalars use numeric fields. Nullable numbers, vectors, cell arrays and structured records use data-only JSON text. Inputs share the same left alignment and label/value columns. Descriptions give the mathematical meaning in a short sentence. Common help is defined once; an entry overrides it only for a different convention. `domainBounds` gives physical coordinate intervals; angular truncation is distinct from basis-function count, and a DG workspace budget is distinct from process memory.

Edit a value to override it directly. **Reset** restores its current personalized-file value or source default; **Reset section** resets that section. No Use switch or quick-validation mode exists. A displayed **Default**, **File** or **Edited** source identifies ownership. Editing a value equal to a default still creates an explicit override; allowed `[]` remains an explicit empty value. Invalid drafts remain visible and block running rather than reverting silently. Searching and changing sections preserve drafts.

Samples are adopted only through **Load study example**. Ordinary runs use the reviewed options; no hidden short-run preset changes resolution, time or output. Automated verification supplies explicit finite numerical data without adding a public mode.

PR exposes `lambda`, the semidiscrete heat problem exposes `diffusivity`, and Van der Pol exposes `initialState`. Their equations, forcing/Jacobian, initial data and references use the same model parameter. Function-valued source/boundary data remain in the MATLAB model source.

## Observation interval and selected times

**Continuous preview** follows the latest available accepted state. A declared `frameRate` follows the example options. Otherwise the preview defaults to 20 FPS; unlimited native rates also use this fallback. GUI rendering is capped at 60 FPS, and positive native rates below 1 FPS retain their actual limit. The drawing-work budget defaults to 100%. Actual FPS still depends on accepted steps and real sampling/rendering cost. Lower the drawing budget for numerical throughput, or disable live plotting and inspect results afterward. Numerical integration is not deliberately slowed to manufacture an animation.

Display shows the effective **Simulation interval** `[0,T]`. **Output schedule** offers:

- **Continuous**: follow accepted states without retaining a time-node trajectory.
- **Every interval**: set `plotInterval` to a positive Δt. Observe 0, Δt, 2Δt, … and T; append T when it is not an interval multiple.
- **Specified times**: set `plotTimes` to a strictly increasing list of nonnegative physical times.

`plotInterval` and `plotTimes` cannot both be nonempty. Switching modes edits those options atomically; the chosen values remain visible as **Edited** and can be reset. The GUI shows the node count and any explicit nodes beyond T. Such nodes remain unreached; they do not lengthen the simulation. The same pure schedule resolver serves GUI, CLI and worker capture.

For example, `finalTime=.2, plotInterval=.05` requests `[0,.05,.1,.15,.2]` without typing a list. Changing T recomputes an interval schedule. Both options empty select continuous preview.

```matlab
app.selectExample("transportStudy");
app.setParameters(struct('method',"uwdg",'integrator',"exrk4", ...
    'resolution',16,'degree',1,'levels',1,'finalTime',.2, ...
    'dt',.01,'cfl',[],'plot',true,'outputDirectory',"", ...
    'plotInterval',.05,'plotTimes',[]));
app.enterExperiment();
run = app.runSelected();
```

For specified times, enter JSON such as `[0,0.015,0.05,0.1,0.2]`; expressions are never executed. Times must be finite, nonnegative and strictly increasing. Steady elliptic workflows have no physical time axis and do not declare these observation options. A convergence table remains a convergence table.

Method-of-lines and physical-field owners explicitly supporting sampled interpolation use the same linear interpolation between accepted physical samples as command-line rendering. This is a display observation, **not an accepted solution, checkpoint or high-order dense ODE output**. A supplied analytic reference is evaluated at the observation time. Other owners retain the first available accepted endpoint at or after a request; they do not invent intermediate states. The frame records requested, observed and supporting accepted times, interpolation policy and source interval. An initial frame exists only when the numerical owner actually supplies its prepared state.

Selected observations are retained independently of the frame-rate ceiling. The GUI plays retained frames in order, including after a fast calculation finishes. **Pause snapshots**, **Play snapshots** and the saved-frame list support inspection without rerunning mathematics. A manual frame selection pauses playback. Manual playback is available even when live visualization was disabled during computation. Unreached times remain explicit, including requests after termination or cancellation. Each method/case has its own pass identifier.

Limits remain 512 requested times, 512 retained frames over the run and 128 MiB cumulative `whos` packet storage. A limit reports outstanding requests without changing the numerical computation. This storage measure is not operating-system peak memory. Continuous preview coalesces frames and does not retain an image trajectory.

## Physical views and performance

The default display-point budget is 12000, configurable from 16 to 200000. It limits sampling, transport and graphics, not the numerical mesh, error quadrature or exported coefficients. Necessary mesh geometry and DG traces are preserved; insufficient budgets are reported rather than truncating the domain.

One view uses one independent Figure. The same geometry/artists are reused; subsequent frames update values and time. CLI and GUI use the same scientific plot styles. Expand-only axis/color ranges make decay visible while admitting new extrema; Auto restores per-frame scaling. Camera changes do not resample or change physical coordinates.

The active view can select a variable, component or kinetic direction. Only that view is reconstructed, rather than the complete phase space. Specular transport distinguishes weighted total density from individual velocity components. Radiation/plasma reconstruction uses physical fields, not raw modal coefficients.

References are shown only when the original model provides them. One-dimensional curves share axes; multidimensional references are separate selectable views. Analytic, exact semidiscrete, numerical fine-reference and angular-quadrature data retain distinct meanings. Reference coordinates and accepted times must match the comparison. Expensive fine-reference studies remain opt-in; postprocessing does not rerun a PDE or execute model callbacks.

A numerical reference saved only at T appears only at that time. It is not reused for earlier observations or interpolated as if it were a reference trajectory. In CLI accuracy studies, solution animation is limited to the last primary case; convergence curves still summarize every measured case. Control and finer-reference solves do not create extra live windows. A reused cached result has no invented time trajectory.

## Run, stop and export

Entering a visible experiment page prepares a worker asynchronously; **Prepare worker** also requests this explicitly. Preparation does not run an example. Readiness and actual PID are displayed; subsequent experiments reuse the same process. The first real MATLAB initialization cost remains. Hidden windows and category-only browsing are lazy.

One service timer handles IPC, latest frames, throttled progress and low-frequency source checks. Dedicated accepted-boundary notifications allow observation nodes independently of progress-text refresh. Worker computations do not run on the GUI event thread.

Stop is cooperative at safe numerical boundaries. It cannot interrupt an atomic factorization. COMPLETED, PARTIAL, CANCELLED and FAILED distinguish full results, retained accepted work, cancellation without accepted work, and failure. Partial results do not invent unfinished accuracy rows.

The result source selector distinguishes the current complete/partial result from history. **Plot result view** opens the selected retained terminal view in its own Figure. The saved-frame selector reviews captured time nodes; **Export figure** exports that selected node when one is chosen, rather than silently substituting the terminal field. Hidden export preserves the caller's Figure and does not rerun mathematics.

Error views use actual grid/time scales and group methods correctly. True zero errors remain zero on a linear axis; missing references or all-failed rows do not create fabricated convergence curves.

Scientific tables export as exact MAT plus readable CSV and a manifest. The compact scientific report includes errors, physical diagnostics, measured time/memory and `DisplayCapture`: requested, observed and supporting accepted times, outstanding nodes and retention-limit diagnostics. It excludes image packets, callbacks, checkpoint internals and solver caches. Raw accepted-result MAT is an explicit advanced export; in time-node mode it includes the retained plain frames. These inspection records are **not resumable checkpoints**. Sampled maximum memory is not a true OS peak.

Closing a workbench requests safe stopping and releases its own worker, live Figure and timer. Independently requested result Figures have their own owners. If the client disappears, the numerical process retains supported unconsumed results in its recovery directory; explicit scientific output is not deleted with IPC.

## Options files and saved sessions

Every public entry has typed named arguments in `<entry>.m` and default data in the adjacent `<entry>.options.json`. The GUI reads these files without running the model. Resolution follows:

```text
adjacent default options < personal options file < explicit named/edited options
```

**Options file...** under General selects a plain `.json`, `.txt` or `.cfg` file and sets the single `configFile` option. **Clear file** removes that selection while retaining the other explicit edits. A file supplies the same public names as the example; it does not contain internal Scheme configuration names. JSON uses one top-level options object, for example:

```json
{
  "method": "h1",
  "degree": 2,
  "resolution": 24,
  "finalTime": 0.2,
  "dt": 0.01
}
```

This is a `heatExample` preset. Unknown keys, invalid types/shapes and incompatible combinations fail before the numerical run. For example, selecting FDM requires clearing an inherited FEM degree with `degree=[]`. Owners also validate their model-specific restrictions; a generic `dt`/CFL exclusion is intentionally absent. Conservation-law CFL scheduling caps accepted-state proposals by `dt`, whereas the legacy method-of-lines Scheme uses a supplied `dt` in preference to CFL.

Files contain data only. They cannot execute callbacks or constructors, load another configuration, change the MATLAB path or define validators. OPTION-only text files use the existing restricted literal/arithmetic reader, for example `OPTION=finalTime=0.2`; JSON fields use JSON values, not MATLAB expressions. Positive infinity uses the exact JSON string token `"Inf"`, only for a numeric option whose declaration allows that limit. Use `mdemat.application.experiment.writeOptions` to write presets: its formatter preserves rectangular cell layouts and this infinity token. Native MATLAB calls retain declared method-object and callback interfaces; those executable values are not serialized into GUI presets.

Relative `outputDirectory`, `outputFile`, `inputDir`, `outputDir` and `referenceFile` values supplied by a personal file are resolved from that file's directory. Directly supplied relative paths retain the caller's current-directory meaning. `configFile` itself is resolved from the caller's directory and stored as a canonical path. A personal file is at most 1 MiB.

| Action | Saved contents | Use it for |
|---|---|---|
| **Export options** / `app.exportOptions(file)` | Reviewed file values plus explicit options, without `configFile` or GUI settings | A directly reusable `configFile` preset; omitted defaults continue to follow source changes |
| **Save session** / `app.saveConfiguration(file)` | Selected example, explicit options/file selection, threads and display policy/budgets | Reopening this workbench setup with **Load session** |
| Scientific report, tables and accepted-result exports | Completed or accepted numerical results | Analysis and inspection; these are not resumable checkpoints |

Export options makes retained relative output/reference paths absolute so moving the preset does not silently change those destinations. Save session does not embed the selected personal file: it keeps its canonical path, so that file must remain available. Older supported session records are imported into the flat options layout; newly saved sessions use that layout. Renamed concrete entries are migrated once. Retired generic conservation/potential-diffusion and boundary-specific Poisson/transport/heat sessions with a personal file require conversion to a current-entry preset; the importer refuses to guess which old defaults or file values should win. It never rewrites that file. A saved session is neither a running process nor a checkpoint.

Saved source/default and personal-file changes are checked while the GUI is idle. Unedited options inherit the changed values; explicit choices, including equal-default values and `[]`, remain. Use **Refresh source** to synchronize immediately. Removed keys and incompatible schemas remain visible conflicts for repair. Default-JSON changes do not require restarting loaded algorithm classes. Shared class, private, resource or native changes require **New session**; the workbench does not clear the user's classes or workspace. Ordinary trusted entrypoint changes can be reloaded locally. Source/default changes during execution request cancellation at a supported safe boundary. Personalized-file identity is checked when a job is queued and invoked; once invoked, it uses frozen file values. Later personal-file edits do not replace those values and must be reviewed before the next invocation.

Returned `Details.Options` records source/default/personal-file hashes, defaults, effective public options, explicit/file keys and their origins. These identities support reproducibility; a fixed `1.0.0` label alone does not identify the experiment.

Batch studies remain available without the GUI:

```matlab
addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'examples','parabolic'));
file = string(tempname) + ".json";
mdemat.application.experiment.writeOptions(file,struct('method',"h1", ...
    'degree',2,'resolution',24,'finalTime',.2,'dt',.01));
result = heatExample(configFile=file,method="fdm",degree=[]);
result.Details.Options
```

Scientific reports retain a compact `Provenance.Options` record: effective
public values, their origins and the entry/default/personal-file hashes. They
omit duplicate default tables and file overlays. A failure before invocation
uses `ReviewedOptions` to distinguish reviewed input from executed input.

The current implementation and verification status is recorded in the
[plan](plan.md). The [earlier responsive-workbench acceptance](../outputs/checks/gui-speed-summary.json)
retains its own source identity; it does not validate later changes. Frozen
measurements and interpretation limits are in the [measurement guide](performance.md).
The [previous workbench acceptance](../outputs/checks/workbench-redesign-summary.json)
and its [visible report](../outputs/checks/pde-workbench-redesign-13/workbench-visible.json)
retain their own historical source identity. Unresolved native access violations and
the earlier worker-startup timeout retain their evidence; subsequent successful runs
do not establish a causal fix.
