# General scalar elliptic equations

The current conforming, Crouzeix–Raviart and weighted-LDG families solve the real scalar equation

\[
-\nabla\cdot(K(x)\nabla u)+b(x)\cdot\nabla u+c(x)u=f
\quad\text{in }\Omega.\tag{E1}
\]

The first implementation supports affine structured boxes and unstructured simplices in one to three dimensions. `ConformingEllipticSolver` uses a scalar H1 space; `NonconformingEllipticSolver` uses the existing nonconforming H1 space; `LdgEllipticSolver` uses a scalar L2 space. They are complete application solvers. The custom `LdgEllipticAssembly` owns the LDG weak-gradient and conductivity stages, and the common FEM forms retain the independent mathematical integrations.

## Coefficients and boundary signs

The symmetric part of the real conductivity tensor must be positive definite; the reaction and Robin coefficients must be nonnegative. A nonsymmetric tensor is permitted when its symmetric part is positive definite. Numeric data are checked at solver construction or first assembly; callbacks are checked at their actual integration points. Sampled checks are not a global ellipticity proof. Each callback is `value(X)` for coordinates `d × nq`. Coefficients are fixed during a solver's cache lifetime. Changes to captured external callback state require `reset()`.

The exterior facets are partitioned into disjoint Dirichlet, Neumann and Robin sets:

\[
u=g_D,\qquad n\cdot K\nabla u=g_N,\qquad
n\cdot K\nabla u+\alpha u=g_R.\tag{E2}
\]

Natural facets not assigned explicitly have homogeneous Neumann data. `boundaryType="dirichlet"` in the problem factory defaults to all exterior facets when no Dirichlet IDs are supplied. `boundaryType="mixed"` preserves an explicitly empty Dirichlet set. Periodic meshes must carry their actual matching facet topology; a boundary callback does not create a periodic pairing.

Constants, scalar/tensor callbacks and explicit cell-coefficient records are supported:

```matlab
K = struct('Layout',"cell",'ElementIds',[2,1], ...
    'Values',reshape([4,2],1,1,[])); % scalar tensor axes precede cell IDs
```

`ElementIds` are distinct positive IDs, and the final `Values` axis follows their declared order. A scalar conductivity is isotropic. A tensor callback returns `d × d × nq`; a drift callback returns `d × nq`. Scalar reaction/Robin callbacks return one value per quadrature point. Loads and boundary values may contain independent solution fields, represented by columns in the assembled load and solution coefficients. Their callbacks use the existing FEM source convention; for a scalar field, one row of sampled values represents one field.

The drift is the advective expression `b.grad(u)`. It is not `div(b*u)` and does not add a conservative numerical flux. This is appropriate for general elliptic transport–diffusion operators; conservation-law fluxes belong to their separate custom methods.

## Conforming and nonconforming weak forms

For a homogeneous Dirichlet test function, integration by parts gives

\[
a(v,u)=\int_\Omega \nabla\bar v\cdot K\nabla u
+\bar v\,b\cdot\nabla u+c\bar v u\,dx
+\int_{\Gamma_R}\alpha\bar v u\,ds,\tag{E3}
\]

\[
\ell(v)=\int_\Omega\bar v f\,dx
+\int_{\Gamma_N}\bar v g_N\,ds
+\int_{\Gamma_R}\bar v g_R\,ds.
\]

`PrimalPoissonSolver.assembleOperator` combines the real stiffness, reaction, `ConvectionForm` and Robin mass stages. `assembleRightHandSide` combines volume and natural loads. Strong constraints, component gauges, linear solve and accepted-solution commit retain the existing sealed lifecycle. The historical Poisson classes remain independently constructible; their concrete stiffness/load/constraint stages continue to support inheritance.

For Crouzeix–Raviart elements, (E3) is evaluated cellwise with the space's actual facet-moment continuity. It has its usual nonconforming consistency error; it is not advertised as exact for arbitrary quadratic patches.

## Weighted LDG construction

Let `M0` be the physical, unweighted L2 mass matrix, and `B_j` the mass-normalized weak derivative in direction `j`. The alternating scalar trace follows the assembly's fixed flux direction. Prescribed Dirichlet values enter a separate lift `g_j`:

\[
q_j=B_jU+g_j(g_D),\qquad
(H_{ij})_{ab}=\int_\Omega K_{ij}\bar\phi_a\phi_b\,dx,
\quad (T_j)_{ab}=\int_\Omega b_j\bar\phi_a\phi_b\,dx.\tag{E4}
\]

The complementary flux trace is the weighted adjoint of this gradient. Condensation gives the positive spatial operator and physical load

\[
A=\sum_{i,j}B_i^*H_{ij}B_j+\sum_j T_jB_j+R+P+R_\alpha,\tag{E5}
\]

\[
L=F+L_N+L_R+L_{D,P}
-\sum_{i,j}B_i^*H_{ij}g_j-\sum_jT_jg_j.
\]

`LdgEllipticAssembly.buildOperators`, `tabulateCell`, `facetData`, `factorMass`, `solveMass` and `condense` are actual protected stages. Specialized algorithms can override them directly. Its public assembly lifecycle validates the space/element/algorithm identity before committing a cache. An injected specialized assembly must match the declared physical coefficients and actual boundary sets. `algorithmParameters` includes any additional mathematical parameters used by a subclass.

The default interior penalty is zero, preserving alternating LDG. The Dirichlet penalty is conductivity-scaled by `(p+1)^2/h`. An optional positive interior jump penalty requires degree at least one: applying that `h^-1` penalty to piecewise constants changes the continuum diffusion and is rejected. This method does not replace or reinterpret the existing gauge-weighted `WeightedAdjointAssembly`, and never substitutes `div(K*u)` for `K*grad(u)`.

The reusable API is:

```matlab
a = mdemat.custom.dg.LdgEllipticAssembly(space,coefficient=K, ...
    reaction=c,drift=b,dirichletFacets=D,neumannFacets=N, ...
    robinFacets=R,robinCoefficient=alpha);
[A,M0,info] = a.assembleSystem();
L = a.assembleLoad(f,dirichlet=gD,neumann=gN,robin=gR);
[q,conductivityFlux] = a.recoverFlux(U,dirichlet=gD);
```

`A` and `M0` are global sparse matrices. `L` is `ng × nFields`; `q` and `conductivityFlux` are `ng × d × nFields`. The recovered flux is the physical L2 projection

\[
p_i=M_0^{-1}\sum_jH_{ij}q_j.\tag{E6}
\]

`Flux` therefore means **positive conductivity flux** `K*grad(u)`. A Fick flux is its negative. For evolution, the sign is `M_rho*U_t=-A*U+L`. Time-dependent source/boundary callbacks are bound by the parabolic owner; this assembly does not guess argument order or independently manage time.

`assembleLoad(...,nFields=n)` explicitly broadcasts a one-column source for `n` fields before evaluating multi-field boundary data. Its default infers the count from the source. `maxBytes` bounds the managed COO numeric buffers and retained Dirichlet trace-plan estimate; it is not a cap on the final sparse matrices or MATLAB/native factorization workspaces. Geometry, normalized gradients and coefficient masses are built once per unchanged identity. No unmeasured speedup is claimed.

## Nullspaces and compatibility

Self-adjoint pure-Neumann and periodic components retain physical compatibility checks and one physical-mean gauge per null component. No source mean is silently removed. When drift or a nonsymmetric tensor leaves a constant right null vector but not a constant left null vector, testing only the integral of the load is mathematically wrong. This implementation rejects that ungauged non-self-adjoint case with `mdemat:elliptic:NonselfadjointNullspace`; a dedicated left-nullspace strategy is a later extension. Full Dirichlet, positive reaction or coercive Robin problems retain ordinary nonsymmetric linear solves. Positive diffusion and nonnegative reaction alone do not prove coercivity for every possible drift: uniqueness remains a model assumption.

The near-null test is relative to the current connected component's matrix units, with no absolute `max(1,...)` floor. Before adding a mean gauge, `constantHasZeroOrderResponse` checks the physical reaction and Robin action on that component's constant. Any resolved nonzero response prevents the gauge, however small it is compared with diffusion. Numeric nonzero reaction without Robin is decided directly; the ordinary numeric-zero/empty-Robin Poisson path creates no extra forms. Callback/cell data use `createReactionForm(...).apply(one)`, and Robin uses the actual `createRobinForm().apply(one)`. Their responses are combined to preserve cancellations allowed by historical signed coefficients. Only a machine-roundoff envelope relative to these zero-order actions is used; neither the diffusion scale nor the user tolerance can erase a small positive term. LDG uses its actual assembly quadrature degree. A variant that changes the model's zero-order mathematics can override this real classification stage.

For a genuinely free constant, compatibility is checked **independently for every field** using

\[
|\mathbf1^*b_j|\le\mathrm{Tolerance}\,(|\mathbf1|^T|b_j|).
\]

A zero reference requires an exact zero moment. Thus an arbitrarily small constant source remains incompatible; its magnitude cannot be hidden by an absolute unit floor or by another field. No mean is removed from such a load. The matrix/constraint tests likewise have no bare unit floor, and overflowing positive reference bounds are conservatively capped rather than allowing a defect divided by infinity.

These distinctions matter for `c=2^-30` or `2^-40`: with `f=c` and homogeneous natural flux the unique solution is `u=1`, not a zero-mean Poisson solution. Similarly a small positive Robin coefficient with matching Robin data pins the constant. Such equations are ill-conditioned next to diffusion, so forward roundoff must be interpreted with their condition number; this never changes the solver tolerance or authorizes an artificial gauge. In double precision, the cancellation error in an original sparse `A*u` can exceed the strict tolerance relative to a very small right-hand side. The solver then reports `mdemat:linalg:ConvergenceFailed`, leaves `Status="FAILED"` and publishes no solution; it does not call an altered mean-constrained equation converged. `TestEllipticGrounding` retains all original unscaled small-coefficient cases and checks that the actual bound linear matrix has `ng` rows, never `ng+1`. Resolvable cases must reproduce the constant; unresolved cases may only fail with that precise convergence diagnostic. Additional coercive examples vary the reaction/diffusion ratio and scale the entire PDE by `2^-40`, `1` and `2^40`, and must actually converge. Disconnected components, callback zero, signed legacy cancellation and per-field compatibility have separate regressions.

## Application entry points and validation

```matlab
p = mdemat.application.elliptic.ellipticProblem(f,coefficient=K, ...
    reaction=c,drift=b,boundaryType="mixed", ...
    dirichletFacets=D,dirichlet=gD,neumannFacets=N,neumann=gN, ...
    robinFacets=R,robin=gR,robinCoefficient=alpha);
[solution,report] = mdemat.application.elliptic.solveElliptic(p,space);
% For repeated right-hand sides, construct the concrete owner once instead.
solver = mdemat.application.elliptic.ConformingEllipticSolver(space, ...
    coefficient=K,reaction=c,drift=b,robinCoefficient=alpha);
```

The concrete classes inherit the actual mathematical stages, while the problem factory remains a plain validated record. Reset preserves the sealed public lifecycle and delegates family cache release to the protected `clearMethodCache` stage. Historical Poisson problems, solvers and examples retain their names and stages.

`TestGeneralElliptic` verifies the advective-form oracle and its matrix-free adjoint, anisotropic variable-coefficient mixed-boundary patches, discontinuous conductivity with constant physical flux, periodic mass/energy identities, correct left-nullspace rejection, real inherited condensation and cache invalidation, the nonconforming family, one/three-dimensional native/recipe cells, multi-field loads and invalid physical/boundary data. These tests use mathematical identities and existing tolerances.

Add `toolbox/examples/elliptic` to the path and call [anisotropicEllipticExample](../../toolbox/examples/elliptic/anisotropicEllipticExample.m) with `meshType="unstructured",dimension=2`. The example runs actual H1 and LDG methods on a common physical problem; `method` can select one family. `Tables.Accuracy` uses independent positive physical quadrature. `LInf` is the maximum over those quadrature samples, not a certified continuous supremum. `plot=true` gives each method one figure with actual mesh edges. Supplying `outputDirectory` writes readable CSV, exact MAT table records and a manifest; no directory is written by default. This quadratic manufactured patch is not a convergence-rate certificate; use [ellipticStudy](../../toolbox/examples/elliptic/ellipticStudy.m) for mesh refinement and boundary experiments, as explained in the [experiment guide](../examples.md).

Current scope is linear scalar coefficients depending on space, affine meshes, and existing element degrees. State-dependent/degenerate diffusion, nonlinear Robin laws, curved geometry and adaptive hp refinement are separate mathematical extensions; the DoC-LDG nonlinear primitive is not conflated with (E1).
