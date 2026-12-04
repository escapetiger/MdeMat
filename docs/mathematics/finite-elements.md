# Finite elements and physical spectral representations

This page documents physical FEM mathematics. Method stages and ownership are
specified in [FEM method objects](../design/fem-method-objects.md). Mathematical
contracts and actual verification results are separate.

## Element, Space and coefficient meaning

`common.fem.Element` owns validated tabulation and coefficient/cache contracts.
Concrete families live in `common.fem.element`; numeric recipe and
explicit-basis constructor remain legitimate representation imports.
`lagrangeElement` supplies simplex Pp or tensor Qp nodal recipes;
`modalElement` supplies discontinuous reference Gram-dual moments. Their
explicit degree is the polynomial degree. The derivative and vector factories
declare physical jets, canonical moments, intrinsic `ValueShape`, degree
convention, embedded polynomial degrees and mapping kind in a numeric recipe.
`orthotopeExpansion(d,p,representation="modal"|"nodal",pattern="P"|"Q")`
retains the compiled monic unit Legendre or Gauss-nodal expansion, mode order
and volume/face rules. The per-axis basis count is `p+1`.
A compiled expansion's `Basis/RepresentationType/Mass/Design/Volume/Flux` and a native `Recipe` are
alternative concrete representations; a recipe does not invent these
compiled tables.

`Space(mesh,element,conformity=element.Conformity)` combines an existing mesh
and the declared entity duals. L2 uses independent cell rows,
\(I(a,K)=a+(K-1)n_l\). Other supported conformities share canonical entity
functionals. Coincident coordinates do not identify disconnected entities.
The same scalar coefficient columns cannot turn a vector element into several
scalar fields: coefficients are `nGlobalDofs × nFields`, independently of
intrinsic value components.

Let \(E_K\) gather canonical dual coefficients and let \(q_K\) be mapped
candidate functions. The local field is
\[
 u_h|_K=q_K^{\mathsf T}T_KE_Kc
       =\Phi_K^{\mathsf T}E_Kc,\qquad
 \Phi_K=T_K^{\mathsf T}q_K.
 \tag{FE1}
\]
`dofIndices` and `gatherCoefficients` implement E only.
[`cellTabulation`](../../toolbox/+mdemat/+common/+fem/cellTabulation.m)
returns the physical-dual basis Phi, including geometry, Piola and entity
orientation exactly once. `scatterMatrix/scatterVector` associate tagged
`physicalDual` local blocks by E; they do not apply T, average shared rows or
solve a mass equation. `localMatrixBlock/localLoadBlock` attach space and
selection identities to caller-built local arrays. Reordered, repeated and
explicit empty selections retain their meaning; missing boundary neighbors
are excluded before entering public assembly.

For scalar identity pullback on affine \(x=b+J\xi\),
\[
 \nabla_xq=J^{-\mathsf T}\nabla_\xi q,\qquad
 H_xq=J^{-\mathsf T}H_\xi qJ^{-1}.
 \tag{FE2}
\]
These candidate chain rules do not by themselves convert physical derivative
DoFs. The actual `Element.dualSystem/constructTransform` stages form
\(D_{ij}=\ell_i^{\rm physical}(q_j)\) and solve an equilibrated small system
for T, preserving the physical units of the public coefficients. Bell uses
\[
 \begin{bmatrix}D_K\\C_K\end{bmatrix}T_K
 =\begin{bmatrix}I\\0\end{bmatrix},\qquad
 (\partial_{n_e}u)|_e\in P_3(e).
 \tag{FE3}
\]
Its geometry-dependent constrained P5 space contains P4 and is not full P5.
The candidate-to-dual transform is rectangular. Argyris is full P5; its
normal-midpoint and normal-mean variants are distinct. Morley shares vertex
values and canonical normal derivative means (or its declared midpoint
variant), and generally has discontinuous value and gradient traces.
CR shares normalized facet value means. Only interval Hermite is H2;
multidimensional Hermite has H1 value traces. BFS is restricted to axis-aligned
rectangles. Bell/Argyris are C1, without whole-edge Hessian continuity.

For RT/BDM and Nedelec, with signed \(\delta=\det J\),
\[
 v_{\rm div}=\delta^{-1}J\widehat v,\quad
 \operatorname{div}v_{\rm div}=\delta^{-1}\widehat{\operatorname{div}}\widehat v,
 \qquad v_{\rm curl}=J^{-\mathsf T}\widehat v,
 \tag{FE4}
\]
\[
 \operatorname{curl}v_{\rm curl}=
 \begin{cases}\delta^{-1}\widehat{\operatorname{curl}}\widehat v,&d=2,\\
 \delta^{-1}J\widehat{\operatorname{curl}}\widehat v,&d=3.
 \end{cases}
\]
Physical integration uses abs(delta), while Piola retains its sign.
Canonical normal/tangential moments, including face coordinate permutations
and dense changes of basis, belong to tabulation. `interpolateCochain` applies
the declared compatible moment functionals and converts to the space's normal
coefficients; it is distinct from point interpolation and ordinary L2
projection. Commuting identities are limited to the declared RT/N1 chains.

`evaluateField/Gradient/Hessian/Divergence/Curl` reconstruct physical values.
The value axes are `nv × nq × ne × nFields`; gradients insert a derivative
axis after nv, and scalar Hessians retain both derivative axes. Input callbacks
receive `X=d × nq × ne`. `interpolateField` applies the declared duals;
derivative elements require explicit `Value/Gradient/Hessian` data as needed,
with no hidden finite differences. `Element.eval/diff/project` on a recipe
refer to the reference cell's dual basis. Actual cell jets and Bell/Piola
coefficients use Space tabulation. The retained scalar `Space.eval` adapter
returns `(nq*ne) × nFields`, and `Space.diff` differentiates reference
coordinates; the named physical evaluators avoid this compatibility layout.
[`locatePoints`](../../toolbox/+mdemat/+common/+geometry/locatePoints.m)
finds all closed-cell incidences of arbitrary physical points. It keeps
disconnected cells distinct even when their boundary coordinates coincide.
[`evaluateAtPoints`](../../toolbox/+mdemat/+common/+fem/evaluateAtPoints.m)
uses the known-cell physical evaluator after location: multiple incidences
require an explicit `trace="first"` or `"all"`, and outside points error
unless `outside="nan"` is requested. The second output maps every value
column to its input point and cell; a NaN outside placeholder has cell zero
and is never sent to the element evaluator. Values retain `nv × samples ×
nFields`, and no trace is averaged. Grid lookup uses axis searches; affine
simplex lookup scans cells in bounded point batches. There is no spatial tree,
curved-cell inverse or arbitrary cross-mesh remapping claim.
Physical-domain checks include coordinate/origin and inverse-map roundoff;
reference-coordinate evaluation retains its strict reference tolerance.
A positive search tolerance broadens locator candidates and does not authorize
field extrapolation: the physical evaluator's own closed-domain test still
filters those candidates, without snapping their coordinates.

[`samplingPlan`](../../toolbox/+mdemat/+common/+fem/samplingPlan.m) supplies
positive physical Gaussian quadrature, using weighted Duffy coordinates on
simplices. Even its one-point simplex rule has the true volume and centroid.
Plans bind their process-local Space, mesh/element values, selected cells and
numeric rule; equal cell counts do not permit reuse on a shifted or different
space. Native `sampleField` returns `nv × nPoints × nFields`; the compiled
scalar default retains its fields-by-points view. An explicit
`valueLayout="componentsFirst"` is available for either representation.
Observation adapters label each displayed row by
`physicalComponent+(field-1)*ValueShape`, with the value shape and field count
retained as metadata.

`interiorSamplingPlan` preserves the compiled Grid interior-axis convention.
Native and simplex display samples carry independent cell traces and explicit
cell connectivity. Triangle patches never use global Delaunay interpolation
across holes or disconnected cells. Three-dimensional point views declare
scatter capability; they do not invent a volume slice or smooth surface.
`nestedSamplingPlan` retains the nested tensor-grid subdivision test and
common physical quadrature, and its identified fine/coarse subplans gather
shared native DoFs through their actual canonical maps.

## Quadrature, weak forms and physical units

`referenceRule` returns reference weights. `cellQuadrature` multiplies them by
abs(det J); `facetQuadrature` uses the intrinsic entity Jacobian and aligns
both sides at the same physical points. Its integration normal is outward
from the minus cell, independently of the canonical dual normal. Point facets
in one dimension have unit intrinsic measure.

With test functions conjugated, the public forms are
\[
 \begin{aligned}
 M_{ab}[R]&=\int_K\overline{\Phi_a}\cdot R\Phi_b\,dx,
 &K_{ab}[A,c]&=\int_K\nabla\overline{\Phi_a}^{\mathsf T}A\nabla\Phi_b
                        +\overline{\Phi_a}c\Phi_b\,dx,\\
 H_{ab}[\mathbb C]&=\int_K\overline{D^2\Phi_a}:\mathbb C:D^2\Phi_b\,dx,
 &D_{ab}&=\int_K\overline{\Phi_a}\operatorname{div}\Phi_b\,dx,\\
 C_{ab}[\nu]&=\int_K\overline{\operatorname{curl}\Phi_a}\cdot
                           \nu\operatorname{curl}\Phi_b\,dx,
 &b_a[f]&=\int_K\overline{\Phi_a}\cdot f\,dx.
 \end{aligned}\tag{FE5}
\]
These are `assembleMass/Stiffness/Hessian/Divergence/CurlCurl/Load`.
The matching `apply*` functions contract local kernels and accept an explicit
forward or adjoint action, including rectangular test/trial spaces.
The full-Hessian contraction counts both mixed entries: for x^2-y^2 the
Laplacian vanishes but the Hessian energy is 8|K|. A Laplacian-only form cannot
replace the Morley plate form.

For constant-coefficient simplex scalar integrands, mass, gradient and Hessian
products need total degrees p_test+p_trial, p_test+p_trial-2 and
p_test+p_trial-4, respectively. Tensor rules use degree in every coordinate;
these total-degree reductions do not apply uniformly to Qp products. Vector
rules use the actual embedded polynomial degrees, rather than the RT/N1 family
index. Current default form rules include an additional degree margin;
`quadratureDegree` is explicit. Variable coefficients, manufactured loads and
nonpolynomial data require their actual product degree or stability under
increased quadrature, not a blanket finite-degree exactness claim.

Projection is the mass equation \(Mc=b[f]\): `projectField` assembles the load
and `solveMass` solves the consistent global mass system. Independent affine
compiled L2 cells retain the local reference Gram solve because their common
Jacobian cancels from both sides. This cancellation does not permit a sum of
local inverse masses for shared DoFs. `multiplicationMatrix` has the separate
meaning \(M^{-1}M[a]\), not a raw weak mass block.

`Space.referenceIntegral(f)` omits the physical Jacobian; `mean(f)` additionally
divides by reference measure. `integrationWeights().'*c` is the physical linear
integral of represented coefficients. For scalar fields its global basis integral is
\(\ell=\sum_KE_K^{\mathsf T}\int_K\Phi_K\,dx\). Reconstruction and this linear integral
use algebraic transpose; Hermitian weak pairings conjugate the test function.

## Constraints and complete equation consumers

Constraints are ordinary sparse affine records,
\[
 c=Pz+g_0,\qquad A_r=P_t^*AP_u,\qquad
 b_r=P_t^*(b-Ag_0).
 \tag{FE6}
\]
`reduceSystem/expandSolution` implement this reduction and recovery.
`dirichletConstraints`, translated `periodicConstraints`, `clampedConstraints`,
`normalTraceConstraints` and `tangentialTraceConstraints` construct the appropriate
value, directional jet or canonical moment conditions. Normal boundary input
is the scalar **outward** flux; tangential input is a physical Cartesian vector.
Neither fixes every vector component pointwise. Bell/Argyris clamping imposes
u, u_t, u_tt, u_n and u_nt at edge endpoints, plus the declared Argyris edge
functional. It leaves u_nn free on a straight smooth boundary segment; corner
constraints combine the incident directional conditions. Morley uses only its
boundary vertex values and normal edge functional.

| Equation and weak problem | Implemented consumer |
|---|---|
| -div(A grad u)+c u=f, Dirichlet values and outward n·A grad u Neumann data; FE5 stiffness/load | [`application.elliptic.solveConformingPoisson`](../../toolbox/+mdemat/+application/+elliptic/solveConformingPoisson.m) for H1; [`solveNonconformingPoisson`](../../toolbox/+mdemat/+application/+elliptic/solveNonconformingPoisson.m) for CR and broken gradients |
| u''''=f in an interval, or clamped Delta^2 u=f with the full-Hessian form FE5; nonzero value/normal-derivative lifting | [`application.elliptic.solveBiharmonic`](../../toolbox/+mdemat/+application/+elliptic/solveBiharmonic.m) for interval Hermite, BFS, Morley, Bell and Argyris |
| sigma=-kappa grad u, div sigma=f; matrix `[M(kappa^-1),-D';-D,0]`, RHS `[-boundaryLoad(g_D);-load(f)]` | [`application.elliptic.solveMixedPoisson`](../../toolbox/+mdemat/+application/+elliptic/solveMixedPoisson.m) for RT/DG Pk or Qk and simplex BDM/DG P(p-1); uniform Hermitian positive kappa, weak pressure data and essential outward flux |
| $\int\overline{\operatorname{curl}v}\cdot\mu^{-1}\operatorname{curl}u+\alpha\overline v\cdot u=\int\overline v\cdot f$, alpha>0, essential tangential moments | [`application.electromagnetic.solveCurlCurl`](../../toolbox/+mdemat/+application/+electromagnetic/solveCurlCurl.m) for Nedelec elements; uniform Hermitian positive mu^-1, scalar 2D curl or vector 3D curl |
| M u_dot+K u=b(t), with fixed P and explicit g_dot(t) | [`application.parabolic.solveConformingHeat`](../../toolbox/+mdemat/+application/+parabolic/solveConformingHeat.m), using existing `common.ode` mass integration |

Pure Neumann or all-flux components require compatibility and a genuine
physical mean gauge; the consumers do not conceal an incompatible source by
pinning an arbitrary row. In the heat reduction,
\[
 (P^*MP)\dot z=P^*\{b(t)-K(Pz+g_0(t))-M\dot g_0(t)\}.
 \tag{FE7}
\]
The time-dependent Dirichlet callback therefore requires its explicit time
derivative. The positive shift in the curl consumer is required; alpha=0 is
not silently regularized or advertised as a gauge-complete Maxwell solver.

## Retained DG, SLDG and numeric records

`custom.dg` owns the LDG/PDG/upwind methods. Its gradient convention
is Q=+grad U, and its mass-normalized elliptic generator has the sign of
+div(D grad u); the Poisson consumer uses its negative. A raw residual or weak
block is distinct from the mass-normalized evolution generator. Neighboring
trial traces use the current test trace's physical points, including admissible
simplex permutations and matching periodic translations. Selected coefficient
pages use real cell IDs. Recipe-backed implementations retain these
same methods; a different penalty method is not implied by a shared form API.
The recipe dispatch is implemented by
[`recipeAdjoint`](../../toolbox/+mdemat/+custom/+dg/recipeAdjoint.m) and
[`recipeUpwind`](../../toolbox/+mdemat/+custom/+dg/recipeUpwind.m).
They form physical weak volume/paired-trace blocks before the cell mass solve;
the former retains the original LDG/PDG penalty choices and the latter the
bias-selected conservative upwind trace. Complete-PDE validation is distinct from these local identities.

The coefficient protocol is part of the retained method scope. The compiled
numeric per-cell D21 path uses the test cell's A_K on both traces and represents
the broken row-wise A_K grad(u) convention. It is not globally conservative
across coefficient jumps. The compiled callback and native recipe D21 paths
use the true coefficient on each physical side for conservative div(Au).
These protocols agree for globally constant A; they are not interchangeable
for discontinuous numeric cell tensors. Upwind retains its own-cell a·n
transport convention.

`WeightedAdjointAssembly` retains the one-dimensional pair
\(Au=c\,a\partial_x(u/a)\), \(A^*u=-c\,\partial_x(au)/a\), under ordinary
physical L2 pairing. c is finite real and a has finite real nonzero samples;
negative real gauges are allowed. Callable gauges require explicit dWeight,
while numeric constant gauges have derivative zero. This does not certify
arbitrary complex gauges or multidimensional reuse of one derivative.

`custom.sldg.CharacteristicElement` is a clipping context composed around a
concrete `ReferenceElement`; Space stores that reference Element.
`SemiLagrangianAssembly` owns its own context and clipped pieces. In the retained
uniform-Grid, constant-velocity regime, the raw reference overlap satisfies
\(B_{\rm ref}(t,t)=M_{\rm ref}\). It is not an extra physical mass/Jacobian
factor. Inflow and history transfer use both time endpoints, and clipped faces
use intrinsic boundary measure. Clipping workspaces are neither shared caches
nor persisted numerical state.

`describeSpace/restoreSpace` save `element.recipe`, `element.expansion` and
`space.fem` schema-five records, including actual method identity and parameters,
recipe or explicit basis, conformity, canonical numbering and quadrature.
Known builtins use fixed construction paths; unknown specialized methods require
a matching trusted prototype. Caches and executable class callbacks are not saved.
Spectral and characteristic representations use their own SPM/custom readers.
A characteristic record stores ReferenceElement and reconstructs a fresh context.
Shared numerical leaf codecs belong to the owning mesh, geometry, function,
interpolation and quadrature modules; SPM does not import FEM orchestration.
`custom.execution.State` retains named blocks, coefficient rows and complete ODE history.

## Weighted representation sums

`custom.kinetic.WeightedSumSpace` is a weighted representation sum; overlapping summands need not
form a direct sum. Its weights multiply coefficient rows before evaluation.
`invLhs(Y,X,CRhs)` removes the known right physical summand;
`invRhs(Y,X,CLhs)` removes the known left physical summand. The returned
samples retain the remaining summand's weight. They are not coefficients or
a unique inverse. To recover coefficients, use that representation's
fit/projection and undo its nonzero coefficient weights explicitly.

## Physical Hermite modes

Let
\[
 M_T(v)=(2\pi T)^{-d/2}\exp(-|v|^2/(2T)),\qquad
 h_\alpha(z)=\prod_{k=1}^d\frac{\operatorname{He}_{\alpha_k}(z_k)}{\sqrt{\alpha_k!}},
 \qquad \psi_\alpha(v)=M_T(v)h_\alpha(v/\sqrt T).
\]
`common.spm.hermiteSpace(d,n,temperature=T)` constructs an independent global
spectral space with these physical modes and the inner product
\(\langle f,g\rangle=\int\overline f g/M_T\,dv\).
`common.spm.MaxwellHermiteBasis` is a genuine `data.function.Product` subclass with its polynomial
and density factors exposed as `Lhs` and `Rhs`. Its evaluation fuses them
before an intermediate polynomial overflows or density underflows. Its
derivatives use
\[
 \partial_v^k\psi_n(v)=(-1)^kT^{-k/2}
 \sqrt{(n+k)!/n!}\,\psi_{n+k}(v)
\]
per axis. `HermiteBasis.maxwellValues(v,T,derivativeOrder=k)` combines the
rising-factorial and temperature factors with the Maxwellian in logarithms
before materializing each derivative. A finite derivative must not be
rejected because the separate factor \(T^{-k/2}\) overflows. The independent
integer-Hermite/factorial oracle in
`TestHermitePhysicalContracts.physicalDerivativesFuseTemperatureBeforeMaterialization`
checks this distinction at \(T=10^{-300}\), as well as ordinary-temperature
analytic derivatives and negative-tail parity.

For normal-probability quadrature \((z_q,w_q)\), physical nodes are
\(v_q=\sqrt Tz_q\). The literal weights for physical samples are
\(W_q=w_q/M_T(v_q)^2\). Their logarithms can be finite even when the
individual \(W_q\) exceed the floating-point range. `common.spm.HermiteProjection`
retains these logarithms and contracts the finite weighted mode matrix
\(B_{\alpha q}=\sqrt{w_q}h_\alpha(z_q)\) instead. `Weights` materializes
only representable weights; otherwise it raises
`mdemat:fem:UnrepresentableHermiteWeights`.

| Operation | Input | Physical quantity |
|---|---|---|
| `Projection.gram()` | none | \(\sum_q\overline{B_{\alpha q}}B_{\beta q}\) |
| `Projection.projectRatio(g)` | numeric nodes × fields, or `g(v)` returning fields × nodes | Moments of \(F=M_Tg\): \(\int Fh_\alpha\,dv\) |
| `Projection.innerProduct(C,D)` | modes × fields coefficients | \(\int\overline{F_C}F_D/M_T\,dv=C^*D\) for normalized modes |
| `Projection.physicalMoments(C,powers)` | coefficient matrix; nonnegative integer powers, one multi-index per row | \(\int v^\beta F_C(v)\,dv\), powers × fields |

For a compiled local expansion, `Element.solveFunctionals` consumes its declared
design equation's data; it does not infer a physical function from arbitrary
point samples. `interpolateSamples` handles the declared point-evaluation design,
while `solveMoments` and `projectSamples` retain their separate Gram contracts.
The independent `common.spm.SpectralSpace` owns `Basis`, `Domain`, `Measure`,
`Projection`, `RepresentationType`, `Mass` and `Design`, without an `Element` wrapper.
`solveMoments(b)` solves its Gram system for known moments;
`projectSamples(samples)` first forms moments from integration-point rows.
These are different input contracts, and there is no implicit physical-function `fit` method. For a high-order distribution supplied as
\(F=M_Tg\), keep its ratio representation explicit:

```matlab
space = mdemat.common.spm.hermiteSpace(1,512,temperature=1);
moments = space.Projection.projectRatio(@(v) 1+0.1*v);
coefficients = space.solveMoments(moments);
physicalValues = space.eval([-1,0,1],coefficients);
```

Dividing already rounded physical samples by a Maxwellian whose tail has
underflowed cannot recover the lost ratio; no generic high-order physical
sample projection is claimed. Existing low-order embedding with
representable `Weights` remains valid. Plasma initial callbacks already
supply Hermite coefficient columns (`ic(x,nh)`); their compiled spatial `Space.fit`
projects those columns in space and never reconstructs a velocity ratio by
`F/M_T`.

Thus mass, momentum and second moments are respectively
\(c_0\), \(\sqrt T c_{e_k}\), and
\(T(c_0+\sqrt2c_{2e_k})\). These formulas are independent regression
oracles, not changes to the basis or measure. High orders 192, 256, 512 and
640 are exercised in `TestHermitePhysicalContracts`; the same class checks
old Product/numeric quadrature records and the compact closed descriptors
`basis.maxwell-hermite` and `quadrature.hermite-physical`.

Higher physical moments use the analytic Gaussian identity
\[
 \mathbb E[Z^k h_n(Z)]=\frac{k!}{2^r r!\sqrt{n!}},\qquad k-n=2r\ge0,
\]
and are zero for the other degree/parity cases. Tensor factors multiply and
temperature supplies \(T^{|\beta|/2}\). Logarithmic scaling contracts these
moments with coefficients before materializing their magnitude; the method
is not limited by the stored quadrature's polynomial exactness. The
regression includes fourth/sixth moments of a one-mode Gaussian and a
scaled 400th moment whose standalone factor exceeds floating-point range.

Cardinal-kernel descriptions store
the authoritative normalized logarithmic weights as well as their numeric
convenience view. This preserves valid geometries whose tiny convenience
weights underflow to zero. Reconstruction checks the logarithms against the
saved nodes and require the declared record format.

`TestFemAssemblyContracts` supplies separate physical polynomial and
conservation checks for reversed traces, mixed inflow, singleton modes,
means/integrals, weighted summand removal, independent elliptic boundary
assembly and semi-Lagrangian clipping ownership. Refinement constructs a
fresh representation/workspace; it does not implicitly prolong coefficients.

## Angular native samples

`custom.kinetic.angularSamples` constructs `AngularSampleSpace`, retaining the native-node discrete-ordinates
representation and the existing explicit `kernel` / `epsilon` choices.
The default very narrow Gaussian separates the native ordinates. Its values
between those nodes are an extension of the supplied Euclidean chart, with
no accuracy or seam/pole equivalence guarantee. A continuous angular
reconstruction requires a separately certified choice; changing the width
alone does not establish constant reproduction or the spherical metric.
Native sample plots should describe their sampling range explicitly.

A zero-sphere has two physical points and supports at most two independent
modal functions. New `common.spm.angularSpace(1,order,reduction='topology')` requests above two
are rejected; interval polynomials remain available through `symmetry`
reduction. Existing numeric descriptors of redundant representations remain
readable, and any requested rank-deficient solve fails explicitly.
