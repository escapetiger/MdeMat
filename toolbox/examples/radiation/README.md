# Radiation transport examples

Each entry returns the same `Version`, `Problem`, `Experiment`, `MeshType`,
`State`, `Solution`, `Tables`, `Report`, `Manifest`, `Visualization` and
`Details` contract. Defaults are declared in the adjacent
`<entry>.options.json`, with typed named arguments in the entry itself.
The GUI reads these same declarations and files without running a model.

| Entry | Mathematical experiment |
|---|---|
| `gaussianRadiationExample` | An initially isotropic Gaussian pulse; retain both original velocity sweeps |
| `beamRadiationExample` | Two-dimensional directional source and discontinuous scattering region |
| `isotropicInflowExample` | Isotropic incoming boundary data and selectable angular representation |
| `radiationConvergenceStudy` | Manufactured diffusive scaling or free transport, with physical error assessment |

All controls are flat named options. `meshType`, `meshSeed`, `resolution`,
`dimension`, `domainLength`, `velocityReduction`, `basisType`, `basisPattern`,
`penaltyType`, `dt`, `cfl`, `finalTime` and the filter/limiter controls govern
the actual model. `orders` retains the original convention: a basis order
is polynomial degree plus one. `integrator="auto"` retains the original
order-to-time-method pairing; an explicit method selects that real method.

```matlab
r = gaussianRadiationExample(meshType="unstructured",meshSeed=3, ...
    reference=false,numeric=true,orders=2,velocityPairs=[1,4], ...
    resolution=[4,4],domainLength=1,finalTime=.01,dt=.001, ...
    cfl=[],verbosity=0);
```

Gaussian/beam studies expose `reference` and `numeric` branches, `orders`,
`velocityPairs` and separate `referenceResolution`, `referenceDegree`,
`referenceDt`, `referenceIntegrator`, `referenceMacroModes` and
`referenceMicroOrdinates`. These reference controls are not silently applied
to the assessed numeric solution. The Gaussian `velocityPreset` selects
`varyNv` or `varyNu`; explicit `velocityPairs` takes precedence. Each pair is
`[nu,nv]`; spherical microscopic grids may use independent per-axis counts.
The actual real macro basis and native nodal micro representation remain
required by the transport kernels. No macro/micro component count is merely
a plot label.

The inflow and convergence entries expose `macroModes`/`microOrdinates`
instead of a second velocity-pair authority. One-dimensional topology is
`S^0`, with at most two independent macro modes and zero/two micro ordinates.
Spherical microscopic geometry uses two quadrature axes. The beam model
retains its two-dimensional direction/normalization contract.

`radiationConvergenceStudy(modelVariant="freeTransport")` selects its exact
transport model. The default `"diffusive"` model uses `decayRate=.1`; its
manufactured forcing and exact solution are rebuilt from the resolved
parameters. Angular normalization is derived from physical dimension and
reduction before any initial/boundary/source closures are made.

`configFile` loads a personal JSON options object or `OPTION=name=literal`
text file. Precedence is **adjacent defaults < personal file < explicit named
arguments**. Explicit defaults and `[]` retain their meaning. Executable
expressions, callbacks, nested config loading and MATLAB path directives
are not accepted as data presets. `Details.Options` records origins and file
identities. Default-file changes are visible to the GUI source synchronizer.

Choose the actual `resolution`, `finalTime`, `dt`, `orders`, angular counts
and scan vectors for the intended experiment. No execution switch silently
changes those numerical values or disables requested plots/files.
Ordinary defaults retain the original research scales. Automatic file output
requires `outputDirectory`; replacement requires `overwrite=true`.
`checkpointPrefix`, `checkpointPostfix` and `checkpointFigureName` customize
Scheme time-checkpoint basenames; empty retains automatic naming. Automatic
case directories remain distinct, while final-study/cache/report names stay
automatic. Gaussian/beam also accept scalar `absorption` and `source` values
(`[]` retains the model), or native CLI coefficient callbacks. Modifying them
requires `reference=false`: the original reference describes a different model.

`plotTimes` and `frameRate` govern direct CLI plotting. Empty `plotTimes`
retains this entry's original automatically chosen observation times. The GUI
reads the same option and observation nodes; display limits do not change
numerical steps. References show their actual physical time and identity;
review/export does not recompute a PDE.
