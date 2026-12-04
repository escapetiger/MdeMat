# Plasma examples

All numerical entries accept the same execution controls and return one result:

```matlab
addpath(fullfile(projectRoot,"toolbox","examples","plasma"));
r = plasmaCollisionExample(meshType="unstructured",meshSeed=3, ...
    resolution=4,modes=4,degree=1,finalTime=.002,dt=.001,cfl=[], ...
    tau0Levels=Inf,verbosity=0,checkpointTimes=[]);
state = r.State;
```

`meshType` selects an actual `Grid` or nonuniform interval `Triangulation`.
`meshSeed` makes the latter reproducible without changing the global random
stream. Both use the historical convention `nx/2` physical spatial cells.
Velocity remains a normalized Hermite expansion on the real line; selecting a
spatial mesh does not change that mathematical representation. The AP method
uses Gauss nodal coordinates on either spatial mesh.

| Entry | Mathematical experiment | Returned tables |
| --- | --- | --- |
| `plasmaConvergenceStudy` | Interlevel refinement of both space and Hermite truncation, across epsilon and collision scales | `Study1_...`, `Study2_...`, etc.; every parameter group is retained |
| `plasmaTimeStudy` | Halved time steps at fixed spatial and Hermite discretizations | `Result` |
| `plasmaOrderStudy` | Fixed-mode spatial order, x/Hermite refinement, time sensitivity, and Hermite tails | `Study1`, `Study2`, etc. |
| `plasmaReferenceStudy` | Fixed-mode spatial and x/Hermite errors against one fine reference | `Study1`, `Study2`, etc. |
| `plasmaAsymptoticStudy` | Asymptotic-preserving epsilon sweep | Physical diagnostics in `Report.Runs` |
| `plasmaCollisionExample` | Collisional and collisionless Landau/two-stream scenarios | Physical diagnostics in `Report.Runs` |

Joint x/Hermite refinement is **not** joint space/time refinement. Each order
estimator retains its stated comparison, component normalization, final time,
and undefined-order flags. Nonnested spatial comparisons integrate over the
union of both meshes' physical interval boundaries. Positive Gaussian nodes
sample each DG field from its own containing cell; traces are never averaged.
This comparison is implemented for scalar affine interval spaces, including
independent coefficient columns, and does not claim a multidimensional overlay.

All public parameters are flat named `options`. Defaults live beside each
entry in `<entry>.options.json`; these files are the same data read by the
GUI. Common controls are `meshType`, `meshSeed`, `plot`, `outputDirectory`,
`overwrite`, `plotTimes` and `configFile`. Numerical controls include `degree`
(the polynomial degree), `basisType`, `basisPattern`, `integrators`,
`splitting`, `resolution`, `modes`, `dt`, `cfl` and `finalTime` where they
have a meaning in that experiment. `resolution` retains the historical
`nx` label, twice the physical interval-cell count; `modes` is the actual
number of retained Hermite modes. The velocity representation remains on
the whole real line: `velocityBounds` controls viewing/reconstruction.

One value has one authority. For example, temporal refinement uses `dtList`,
not an ignored second scalar `dt`; the reference and order diagnostics use
`studies`, `nxList`, `initialModes`, `referenceNx` and related scan controls,
not a hidden base mesh override. Split APDGHS requires two `integrators`,
with `be` or `sdirk2` for its nonlinear factor. Empty `splitting` selects an
unsplit method and requires one integrator. An explicit `dt` takes precedence
over `cfl` in experiments exposing both controls.

```matlab
r = plasmaTimeStudy(meshType="unstructured",meshSeed=3, ...
    resolution=8,modes=8,finalTime=.02,dtList=[.004,.002,.001], ...
    temperature=1,amplitude=.05,verbosity=0, ...
    outputDirectory=fullfile(tempdir,"plasma-time"));
disp(r.Tables.Result);
```

A personal JSON object, or an `OPTION=name=literal` text file, can supply the
same public names through `configFile`. Resolution order is **source defaults
< personal file < explicit named arguments**; even an explicit default value
or `[]` overrides the file. Files contain data only, not callbacks or path
setup. Physical `domainLength`, `temperature`, `amplitude`, `waveNumber` and
collision parameters are resolved before constructing equilibria and initial
data. Empty `waveNumber` derives the fundamental periodic mode from the
resolved domain. `tau0=Inf` is the collisionless limit; JSON uses the exact
string token `"Inf"` for that documented numeric limit.
Time, order and reference studies select `modelVariant="ex01ldh"` (constant
equilibrium on `[0,L]`) or `"ex01ldi"` (sinusoidal potential on `[-L,L]`).
An omitted wave number is respectively `2*pi/L` or `pi/L`. Reference cache
identity and time-checkpoint case directories keep these models distinct.

```matlab
r = plasmaCollisionExample(configFile="my-collision.json", ...
    finalTime=.02,dt=.001);
r.Details.Options                 % origins, file identities and actual policy
```

Numerical controls and scan vectors are explicit. Small experiments select
smaller `resolution`, `modes`, `finalTime` and the appropriate scan vectors;
there is no second execution mode or implicit numerical preset. The GUI and
CLI use the same effective options recorded in `Details.Options`.

An explicit output directory enables checkpoint, table and report exports;
existing outputs require `overwrite=true`, except for verified compatible
checkpoint reuse. No implicit cache is read from the default output path.
`checkpointPrefix`, `checkpointPostfix` and `checkpointFigureName` customize
actual Scheme time-checkpoint basenames; empty values retain automatic names.
Custom names keep separate automatic case directories. Final-study tables,
cache files and reports retain their scientific automatic names.

Results contain `Version`, `Problem`, `Experiment`, `MeshType`, `State`,
`Solution`, `Tables`, `Report`, `Manifest`, `Visualization`, and `Details`.
`Solution` is the accepted DOF record. `Tables` contains named MATLAB tables;
`Details.StudyData` preserves all original study payloads. Live states and
figure handles are not portable checkpoints. The version remains `1.0.0`.

`mergePlasmaResults(inputDirectory,outputDirectory,groupBy)` is a separate,
non-numerical postprocessor. It merges verified exported tables while
preserving scientific identity and exact parameter values. Set
`overwrite=true` only to replace an existing merged output.

The spatial multiplier remains a replaceable mathematical stage:
`DghsScheme.Multiplier` and `ApDghsScheme.MultAmb` consume scalar physical-field
callbacks. Force and Poisson coupling use the matrix returned by that stage,
including a research method's non-diagonal replacement. Native interval
callbacks reconstruct the accepted FE field at the supplied physical points,
without averaging DG traces. Their default mass-normalized multiplication uses
positive Gaussian quadrature exact through at least `3*p`, including cubic and
quartic elements; explicit expansions retain their owned quadrature contract.
See [the multiplier and stage definitions](../../../docs/mathematics/plasma.md)
for the nodal-product convention and independent mathematical tests.
