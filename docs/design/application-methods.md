# Application methods and numerical ownership

MdeMat retains mathematical method families and exposes the numerical stages that their complete solvers actually execute. A method is specialized by inheriting its concrete class or supplying its actual component. Factories and the `solve*` functions only select and construct a method; they do not select mathematical branches inside a shared numerical loop.

## Complete solver families

| Mathematical method | Actual owner | Protected numerical stages |
| --- | --- | --- |
| Mixed DG Poisson | `elliptic.LdgPoissonSolver < PoissonSolver` | `assembleSystem`, `assembleLoad`, `recoverFields`, `createAssembly`, `createLinearSolver` |
| Eliminated DG Poisson | `elliptic.PdgPoissonSolver < PoissonSolver` | The same stage boundaries, with its own primal equations |
| Conforming/nonconforming gradient form | `ConformingPoissonSolver` / `NonconformingPoissonSolver < PrimalPoissonSolver` | Form/load/boundary construction, affine constraints, component gauges, linear solve, reconstruction |
| Full-Hessian beam/plate | `elliptic.BiharmonicSolver` | `createHessianForm`, `assembleLoad`, `createConstraints`, `solveSystem` |
| Mixed RT/DG or BDM/DG | `elliptic.MixedPoissonSolver` | Mass/divergence forms, pressure load/trace, normal constraints, linear solve |
| Positive-shift curl-curl | `electromagnetic.CurlCurlSolver` | Curl/mass forms, load, tangential constraints, linear solve |
| Conforming heat | `parabolic.HeatSolver` | Mass/stiffness forms, load, reduction, time-source construction, full-space expansion |
| Upwind/characteristic DG advection | `UpwindAdvectionSolver` / `SemiLagrangianAdvectionSolver < AdvectionSolver` | Initial projection, actual assembly factory, transport/transfer application, runtime monitor factory |
| LDG diffusion | `parabolic.LdgDiffusionSolver` | Initial projection, actual assembly factory, diffusion assembly, runtime monitor factory |
| General diffusion/drift/reaction elliptic | `ConformingEllipticSolver` / `NonconformingEllipticSolver` / `LdgEllipticSolver` | Actual physical forms or weighted LDG assembly, boundary partition, left/right null checks, constraints, flux recovery |
| Capacity/reaction diffusion | `HeatSolver` / `LdgReactionDiffusionSolver` | Physical mass/stiffness/Robin stages, independent source and natural lifts, actual ordinary ODE, accepted-time recovery |
| Nonlinear conservation laws | `hyperbolic.ConservationLawSolver` | `projectInitial`, `createAssembly`, `prepareEquation`, `proposeStep`; concrete numerical flux/volume/facet/mass stages |
| Doubly conservative potential diffusion | `parabolic.DoublyConservativeDiffusionSolver` | Real potential/auxiliary/modified flux/source stages; optional conservation-law convection and accepted auxiliary recovery |
| Separated slab transport/scattering | `radiation.LowRankTransportSolver` | `buildSeparatedOperator`, `createIntegrator`; optional actual low-rank integrator injection |

These are different mathematical families. There is no project-wide `Solver` parent or universal equation interface. A short concrete H1/CR constructor is intentional: it fixes the conformity invariant while sharing the same gradient-form calculation.

### DG Poisson

Let (G_{12,d},G_{21,d},G_{11,d}) denote the existing mass-normalized adjoint-pair operators and let (b_{11},b_{21,d}) be their physical boundary lifts. LDG solves

\[
\begin{bmatrix}
-\sum_dG_{11,d}&-G_{12,1}&\cdots&-G_{12,D}\\
-G_{21,1}&I&&\\
\vdots&&\ddots&\\
-G_{21,D}&&&I
\end{bmatrix}
\begin{bmatrix}u\\q_1\\\vdots\\q_D\end{bmatrix}
=
\begin{bmatrix}f+b_{11}\\b_{21,1}\\\vdots\\b_{21,D}\end{bmatrix}.
\]

`LdgPoissonSolver.assembleSystem` builds this block system. `PdgPoissonSolver` instead uses its Schur elimination,

\[
-\sum_d(G_{11,d}+G_{12,d}G_{21,d})u
=f+b_{11}+\sum_dG_{12,d}b_{21,d},
\qquad q_d=G_{21,d}u+b_{21,d}.
\]

The base retains physical compatibility checks, the mean constraint for periodic problems, actual linear-method binding and accepted-result publication. Changing one assembly stage does not replace these safeguards.

### Variational solvers

The conforming/CR family uses

\[
a(v,u)=\int_\Omega\nabla\bar v\cdot A\nabla u+c\bar v u.
\]

Its conformity selects the trial/test space; the shared formula does not erase the distinction between a conforming and a broken gradient. Biharmonic uses the full Hessian product. Mixed Poisson uses

\[
\begin{bmatrix}M_{\kappa^{-1}}&-D^*\\-D&0\end{bmatrix}
\begin{bmatrix}\sigma\\p\end{bmatrix}
=\begin{bmatrix}b_{\partial p}\\-b_f\end{bmatrix}.
\]

Curl-curl uses (a(v,u)=(\operatorname{curl}v,\nu\operatorname{curl}u)+\alpha(v,u)\), with a strictly positive shift. Each owner constructs actual `common.fem` forms. A specialized form's `localMatrix` participates in both assembly and matrix-free application; the application does not reconstruct it from a name.

### Spatial cache binding

The primal, biharmonic, mixed, curl-curl and heat owners expose the protected
`spatialParameters()` stage. A variant declares extra mathematical parameters
as an ordinary-value struct and uses those same parameters in its actual form
construction stages. Counters, right-hand sides and boundary requests are not
spatial parameters. A small identity combines this record with each immutable
`Space.Identity` and the actual element's mathematical identity; the owner does
not copy or serialize the full Space on every solve.

Changing declared parameters between operations invalidates the spatial matrix
and related numerical caches. A change during assembly, loading, solving or
recovery fails with `mdemat:application:SpatialParametersChanged` before publishing
a solution, and discards incompatible caches. Heat additionally clears reduced
operators and the constraint map. Newly assembled matrices must match their
physical spaces and contain finite values before cache publication. Constructor
coefficient callbacks remain frozen for the prepared lifetime: after changing a
callback's externally captured data, explicitly call `reset()`.

The independent numerical regression is `TestSpatialCacheIdentity`; the
mathematical and failure contracts are described in [elliptic methods](../mathematics/elliptic.md#变分方法的空间缓存身份).

### Heat and accepted time

For (u=Pz+g(t)), the method evolves

\[
P^*MP\,\dot z=-P^*KPz+P^*(b-Kg-M\dot g).
\]

`reduceOperators`, `reduceLoad`, `createTimeSource` and `expandSolution` correspond to these terms. The injected actual ODE method owns temporal history and the accepted endpoint. Stopping early expands (u) with boundary data at that endpoint, and returns `PARTIAL` with that same time. A requested final time is not substituted for an unaccepted state.

## Existing physical Scheme families

The established Poisson, advection, diffusion, plasma and radiation `Scheme` subclasses remain useful combinations of physical state, numerical stages and observations. They are not replaced by a second global workflow framework. DGHS/APDGHS execute the actual root splitting method's substep order and effective durations; their physical callbacks supply the actual streaming and force actions. A `tSplitName` label cannot override an injected method's real composition. The explicit upwind, semi-Lagrangian and LDG `Scheme` constructors also accept the actual time method, and their `createAssembly` factory supplies the real assembly instance.

Physics stages are protected where specialization is meaningful. Numerical work still calls the same stage: this is not an additional notification hook. A source workspace for radiation retains the actual state subtype while keeping candidate fields and mutable sum weights independent from the accepted state.

## Safe construction and temporal binding

`Scheme` constructors establish only private base invariants and retain the supplied options. Every concrete owner finishes its own constructor after assigning its parameters:

```matlab
function obj = MyAdvectionScheme(parameter, varargin)
    obj@mdemat.application.hyperbolic.UwdgScheme(varargin{:});
    obj.Parameter = parameter;
    obj.completeConstruction('MyAdvectionScheme');
end
```

The sealed `completeConstruction` returns immediately in a parent constructor whose declared class differs from the actual object. In the leaf it calls the inherited `setup`/`configure` stages, applies observations, binds configured resources and freezes the numerical configuration. Thus a derived default, validation rule or resource stage can use the actual nondefault private parameter. Invalid supplied configuration still fails during construction. There is no first-read initialization; an external descendant that omits its completion call receives `mdemat:execution:Scheme:ConstructionIncomplete` at configuration or numerical execution boundaries. A further subclass needs its own constructor and completion call, even when it adds no fields.

`bindConfiguredResources` is a protected construction stage. A specialization calls its parent implementation before binding its own resources. `OdeScheme` creates or accepts the actual structured/splitting method there, after the complete configuration is available. Assigning `TDisc` between runs requires the frozen `tFinal`, the configured split/unsplit form and the actual split factor count to agree. A successful change of owner clears `L`, `F`, `M` and `S` into the matching scalar or factor layout; assigning the same handle preserves those terms. Validation failure leaves both owner and terms intact. An active numerical run cannot replace its temporal owner. The method's real stage implementation remains in effect; configuration labels never reconstruct a replacement for an injected object.

## State, cache and commit

`State.copy` uses MATLAB's native `matlab.mixin.Copyable` protocol, preserving the actual dynamic type and its private numeric parameters. Generic `refine` creates a fresh numerical workspace with no registered DOF/coefficient/history fields. Physical Hermite and macro/micro families retain their required empty slots while clearing the values; this preserves their existing state schema and initialization contract. `MacroMicroState.stageWorkspace` additionally retains source coefficients and modal metadata, and owns independent mutable velocity weights.

The seven macro/micro projection convenience methods also use an independent
copy of the actual state class. Unlike a fresh time-stage workspace, this local
projection copy retains accepted coefficients required by outflow traces. It
starts with empty sampling caches and independently owned summand weights.
Actual `macroImpl` and `microImpl` stages dispatch on that copy, including leaf
parameters. The original Cache/Status remain unchanged on success and failure.
Callbacks cannot reenter its projection/lazy interfaces or replace its sampling
cache, modal metadata or scaling while a projection is active; cleanup always
releases this local lease. Public DOF/coefficient fields remain ordinary state
inputs: this does not promise rollback of arbitrary callback side effects.
`ProjectionRunning` is a transient local guard and is absent from both numeric
records and runtime workspace records. See
[projection mathematics](../mathematics/radiation.md#宏微投影的局部工作区).

`Scheme` captures explicitly declared, in-memory numeric state and the actual temporal owner before each controlled proposal. `preStep`, `step`, finite-field validation and `postStep` must succeed and commit the prepared endpoint exactly once. A numerical failure synchronously restores this workspace, temporal history and declared method caches. Derived owners extend `captureMethodWorkspace` / `restoreMethodWorkspace` for their own mutable numerical fields. Plasma and steady Poisson also capture the actual linear solver's accepted bindings, factorization and diagnostics.

Runtime workspace records use MATLAB copy-on-write arrays. They do not reflect over arbitrary properties, serialize callbacks, clone the entire framework or promise rollback of external callback side effects. Plotting, checkpoint writing and accepted observers run after numerical acceptance; their failure leaves the accepted numerical result committed.

`OdeScheme` uses the actual structured/splitting owner’s `captureWorkspace` / `restoreWorkspace` for these in-memory numerical transactions. They preserve its clock, history slots, mass terms and actual linear-solver caches without requiring a valid file checkpoint. A specialized Scheme may legitimately keep accepted fields in State while its temporal object supplies the clock; empty temporal solution-history slots do not make that running process invalid.

Persistence is separate from this runtime transaction. State numeric records are validated by their owning codec. Restoring a specialized state requires an explicit trusted prototype; its mathematical parameters must agree with the record. For an explicit cross-space import, saved builtins are first reconstructed by the owning fixed safe decoder on the saved grid. Only an unknown method requiring executable specialization is retried with the actual trusted prototype, which must match; it never falls back to a parent class. A saved class name never selects code to execute.

A checkpoint may use a fresh, uninitialized prototype. After validating the actual Scheme and its physical configuration, `MolScheme.prepareCheckpointState` derives only owner-declared layout. For radiation, `MmDgScheme.initializeLayout` is the same phase used by fresh initialization: it sets decomposition and scaling from the frozen configuration. It does not evaluate initial data, assemble operators, change history or restore a clock. State parameter validation remains strict; a saved layout disagreeing with that independently derived layout is rejected. The caller’s prototype is copied before this phase and is never initialized or mutated.

## Functions intentionally retained

Problem records, boundary sampling, coefficient validation, DG recipe kernels, rank-factor operations, scalar diagnostics and plain-value codecs remain functions. Characteristic quadrature evaluates the actual reference element at its clipped nodes through `Element.eval`/`diff`; it does not bypass specialized reference stages by sampling a separate basis. Angular native-sample spaces retain their coefficient-factor caches while exposing actual factor/apply stages. The independent helpers have no accepted-state lifecycle that would justify a class. `solvePoisson`, `solveAdvection`, `solveDiffusion` and the variational `solve*` entry points remain construction conveniences for the actual classes, preserving existing array layouts, residual meanings and checkpoint/history semantics.

The lower-triangular Hermite force substitution is shared by DGHS/APDGHS ODE
stage callbacks and `HermiteForceStageSolver` in the small private function
`plasma/private/solveHermiteStage`. Each actual time method continues to own its
stage residual acceptance. The kernel has no lifecycle or persistent state;
[its recurrence](../mathematics/plasma.md#hermite-隐式阶段的共享三角递推)
is checked against a full coupled sparse system.

## Verification

`TestApplicationStageOwnership` exercises injected methods, early accepted heat stopping, specialized real FEM forms, compiled/recipe penalty dispatch, characteristic cache failure, trusted typed MAT/JSON state restore, independent macro/micro scratch, actual root plasma composition and numerical rollback versus accepted-observer failure. Original application, variational, evolution, plasma, radiation, persistence and low-rank regression assertions remain in place. Each verification run must record its actual source and outcomes.
