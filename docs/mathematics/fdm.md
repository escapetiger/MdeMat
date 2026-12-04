# Cartesian finite differences

This page specifies the Cartesian family. The independent unstructured
polynomial family and its precision/boundary contracts are described in
[Generalized finite differences](finite-difference.md#非结构节点广义差分).

The implementation is `mdemat.common.fdm`. It uses the existing
`mdemat.data.mesh.Grid`; it does not introduce a second grid, operator
hierarchy, time integrator, or nonlinear iteration. Full problem entry points
are in `mdemat.application.elliptic` and `mdemat.application.parabolic`.
The mathematical construction, extension boundary and actual method stages are specified below.

## Sampling and layout

`derivativePlan(grid,orders,...)` accepts one-, two-, and three-dimensional
Cartesian grids. Each row of `orders` is a multiindex. `location="node"`
selects vertices; `"cellcenter"` selects centroids. A scalar location or
`periodic` flag expands to all axes. A periodic nodal axis omits its repeated
right endpoint. Nonuniform axes are the original Grid coordinates.

For shape \((n_1,\ldots,n_d)\), samples follow `ndgrid` and MATLAB column order:

\[
i=1+\sum_{j=1}^d(i_j-1)\prod_{k<j}n_k. \tag{F1}
\]

Scalar fields are `U(N,q)`, with one field/RHS per column. Vector fields and
gradients are `V(N,d,q)`. Two-dimensional curl is scalar; three-dimensional
curl is a vector. No routine guesses a component dimension or calls `squeeze`.
The sample shape is derived from Grid and location; it is not a second
writable field in the plan. Boundary indexing reuses `data.index.MultiIndexer`.

## Weights and local stencils

`weights(x0,x,orders)` implements the Fornberg recurrence. For each requested
order \(m<s\), the weights satisfy

\[
\sum_{\ell=1}^s w_\ell^{(m)}(x_\ell-x_0)^r
   =r!\,\delta_{rm},\quad 0\le r<s. \tag{F2}
\]

Coordinates first receive a common binary scaling, before subtraction.
The local diameter is represented by a mantissa/exponent pair, so a diameter
larger than `realmax` need not overflow before an otherwise representable
first derivative is formed. The recurrence visits nodes in stable distance
order, then restores the original sample order and physical derivative units.
Duplicate/unresolvable nodes, an overflowing recurrence, or unrepresentable
nonzero coefficients raise explicit errors. High order is constrained by
working precision and the declared `maxBytes`, not by a claim of unlimited
accuracy. The certificate gives `PolynomialDegree`, normalized
`MomentResiduals`, `ScaledWeightNorm1`, and `MinimumSeparation`.

`axisStencil(x,m,width=...,boundaryWidth=...,side=...)` separates template
selection from differentiation. The centered/forward/backward window is moved
inside a nonperiodic source interval near its ends. Boundary rows can use more
points. Explicitly overwide requests fail rather than silently lower order.
For periodic axes, physical source coordinates are translated by integer
periods before weights are generated; only storage indices are reduced modulo
the number of samples. Ghost coordinates must be explicit.

A versioned stencil has `SourceSize`, `TargetSize`, `DerivativeOrder`,
`Storage`, `Kernel`, and `Certificate`. An indexed kernel stores row offsets,
column indices, and weights. A declared uniform grid can use shared interior
weights with separate boundary rows after checking agreement at roundoff.
`stencilMatrix` constructs a sparse matrix; `applyStencil` performs local
weighted reductions. Transpose and adjoint scatter into source rows, with
conjugation only for the adjoint. Public mutable records are validated on use.

General separated template families have local error \(O(h^{s-m})\).
Symmetry may improve this order. An arbitrary nonuniform three-point second
derivative does not automatically have second-order local accuracy.

## Tensor derivatives and vector calculus

Let \(D_j^{(m)}\) denote an axis derivative. For multiindex \(a\),

\[
D^a=D_d^{(a_d)}\otimes\cdots\otimes D_1^{(a_1)}. \tag{F3}
\]

Zero orders are implicit identities. A plan stores each required axis/order
factor once, without a global matrix or full coordinate tensor.
`applyDerivative(plan,U,term=k,operation=...)` reshapes and permutes one axis
at a time; transpose/adjoint reverse the order of factor actions.
`derivativeMatrix` explicitly assembles sparse Kronecker factors under a
separate byte budget. `operation="adjoint"` is the Euclidean adjoint, not an
unannounced quadrature-weighted adjoint.

`gradient` and `divergence` use the unmixed first derivative terms.
`laplacian`/`laplacianMatrix` sum the **direct second derivative terms**:

\[
\Delta_h=\sum_jD_j^{(2)}. \tag{F4}
\]

This is generally different from `divergence(gradient(U))`. In particular,
centered collocated first derivatives can annihilate a checkerboard mode that
the direct second derivative does not annihilate. No generic SPD, conservation,
SBP, or mimetic guarantee follows from this API.

## Boundary equations and elimination

Each numerical face specification is a struct with `Axis`, `Side`, `Alpha`,
`Beta`, and `Values`, describing

\[
\alpha u+\beta\partial_nu=g,\qquad n=-e_j\text{ or }+e_j. \tag{F5}
\]

Values are face-sample-by-field, in the other axes' `ndgrid` order; scalar
values and scalar coefficients expand over the face. `boundaryRows` builds
`C*u=g`, using an independent one-sided first derivative for the outward
normal. It returns a versioned record containing `Matrix`, `Values`, `RowIds`,
`IsDirichlet`, `FixedIndices`, and `FixedValues`.
Coincident Dirichlet values must agree. Competing normal/Robin corner equations
raise an error. `faceMasks={mask1,...}` explicitly selects retained corner
conditions; there is no silent last-face overwrite. Periodic axes are DOF
identification, so they reject face equations. Cell-centered boundaries use
ghost extension rather than falsely treating the first center as a face.

`applyBoundary(A,b,c,method="eliminate")` uses free/fixed indices for

\[
A_{ff}z=b_f-A_{fb}g. \tag{F6}
\]

It preserves the Hermitian structure of a Hermitian matrix. Recovery contains
only `Size`, `FreeIndices`, and `FixedIndices`; reconstruct using
`U(recovery.FreeIndices,:)=z` and
`U(recovery.FixedIndices,:)=c.FixedValues`.
`method="replaceRows"` replaces distinct declared rows by `C` and `g`.
Both modes accept a numerical matrix or an action record
`struct('Size',[N,N],'Apply',@(u)...,'Adjoint',@(v)...)`. An unavailable adjoint
stays unavailable. In the replacement case the implemented adjoint is

\[
A_b^*v=A^*(v-E_RRv)+C^*Rv. \tag{F7}
\]

Optional `leftNullspace`, `rightNullspace`, and `gauge` explicitly declare
\(Z_L,Z_R,G\). They are checked against the boundary-treated system:
\(A^*Z_L=0\), \(AZ_R=0\), \(Z_L^*b=0\), and full rank of \(GZ_R\).
No incompatible forcing is projected away. One gauge is required per declared
right null mode; a plain sum of forcing is not an adequate test for a
nonsymmetric Neumann closure.

## Polynomial ghost extension

`ghostClosure(x,b,alpha,beta,side=...,ghostNodes=...,polynomialDegree=p)`
determines a polynomial of degree p from p nearby real samples and one F5
condition. For \(t=(x-b)/h_*\), its last constraint row is

\[
\alpha q(0)+\beta n h_*^{-1}q'(0)=g. \tag{F8}
\]

A scaled QR solve constructs the local map; no inverse or normal equations
are formed. Rank and reconstruction diagnostics are returned. Pure Dirichlet
closure excludes a coincident nodal endpoint from the p independent samples.
Selected singular Robin closures fail explicitly; callers can choose another
set of samples or use boundary equations.

The returned `Eext`, `Bext`, `SourceNodes`, `PhysicalRowIds`, and `GhostRowIds`
include the complete insertion ordering:

\[
u_{ext}=E_{ext}u+B_{ext}g,\qquad
D u_{ext}=(SE_{ext})u+(SB_{ext})g. \tag{F9}
\]

Each axis can receive lower/upper records through `axisClosures`.
The plan combines them once with a single real identity block and an explicit
`BoundaryOrdering`. It never multiplies two full extensions together.
`applyDerivative` and all vector calculus routines apply only the linear part.
`boundaryLift(plan,g,term=k)` computes the separate affine term.
Here `g` has shape `tangentialLines-by-faces-by-fields`.
Different component boundary coefficients require different plans.
First-stage ghost terms are unmixed; mixed derivatives use already closed
one-sided/periodic factors. Coupled corner ghost closures are not implied.

## Actual problem entry points

- `application.elliptic.solveFiniteDifferencePoisson(grid,f,bc,...)` solves
  \(-\kappa\Delta u=f\), with nonzero mixed boundary equations, periodic
  gauges, or supplied ghost `boundaryData`. Linear solves use `common.linalg`.
- `application.parabolic.solveFiniteDifferenceHeat(grid,u0,T,bc,...)` solves
  \(u_t=\kappa\Delta u+f\) with static Dirichlet or periodic boundaries and
  the existing `common.ode` integrator selected by `method`/`dt`.
- `application.elliptic.solveFiniteDifferenceReactionDiffusion(grid,f,R,dR,bc,...)`
  solves \(-\kappa\Delta u+R(u)=f\) through
  `common.optimize.solveNewton`. `R` returns the full scalar field; `dR`
  returns a diagonal vector or a Jacobian. Fixed Dirichlet variables are
  eliminated; row-replaced boundary equations receive no reaction term.

They return numerical solution/report records without default graphics or
filesystem effects. The runnable [Poisson](../../toolbox/examples/elliptic/poissonExample.m), [reaction-diffusion](../../toolbox/examples/elliptic/reactionDiffusionExample.m) and [heat](../../toolbox/examples/parabolic/heatExample.m) applications live in their mathematical problem directories; FDM is their numerical method rather than another application family.
The compact/SBP/mimetic/mapped-grid extensions remain outside this first
implementation; none is advertised through an empty public API.

## Validation and performance

`tests/unit/fdm` checks rational formulas and polynomial moments, shuffled and
extreme coordinates, nonuniform/periodic stencils, complex adjoints, tensor
layout, vector calculus, budgets, Robin signs, ghost maps, corner choices,
Dirichlet elimination, actual left nullspaces, and independent gauges.
`TestFdmApplications` and `TestFdmGhostConvergence` check manufactured PDEs,
spatial and temporal convergence, direct nonlinear residuals, and the local
boundary accuracy of nodal/cell-centered ghost formulas.

`finiteDifferenceBenchmark(meshType="structured")` and
`finiteDifferenceBenchmark(meshType="unstructured")` compare the sparse and
stencil actions of the same actual Cartesian or generalized discretization.
The single result record exposes measurements in `result.Tables.Performance`
and runtime/method identity in `result.Details`. Complex forward and adjoint
agreement are checked before reporting timings. `timeit` measures independent
prepared-operator construction and warmed actions; `SparseAssemblySeconds`
records one cold public `matrix()` call using `tic`/`toc`, since repeated calls
would time its cache. `PlanBytes`/`SparseBytes` are visible `whos` storage,
excluding process peak and object heap allocations. No speed advantage is
assumed for either representation. Native evidence is recorded by the runner.

The public FDM problem entries use named `meshType`, `meshSeed`, `plot=false`,
`outputDirectory=""`, `overwrite=false` and optional `configFile`.
Typed declarations and adjacent `.options.json` files define their actual
contracts; personal files and explicit options override those defaults. A nonempty output
directory explicitly writes the exact tables and manifest. For periodic
simplicial meshes, initial and reference data use
`GeneralizedLaplacianOperator.Plan.Points`; repeated boundary vertices are one
unknown, with the map available in `solution.VertexToNode`. Plotting restores
shared endpoint values solely for the physical display.

```matlab
result = heatExample(meshType="unstructured", meshSeed=7);
result.Tables.Accuracy
result = poissonExample(meshType="structured", resolution=[24,20], ...
    plot=true, outputDirectory="poisson-results");
% Checkout-only performance benchmark, outside the installed applications.
addpath(fullfile(mdemat.utils.environment.projectRoot(),'benchmarks','fdm'));
performance = finiteDifferenceBenchmark(meshType="unstructured");
performance.Tables.Performance
```

## 具体方法与实际阶段

`FiniteDifferenceOperator` 管理固定笛卡尔采样的准备状态与缓存；`DerivativeOperator` 表示一个混合偏导数，`LaplacianOperator` 表示各方向直接二阶导数之和。已有 `weights`、`axisStencil`、tensor/CSR 作用、ghost 与约束消元仍是独立函数，不建立跨 FEM/SPM 的通用 Operator 类型。

\[
D=\sum_k c_k\bigotimes_{j=d}^{1}D_j^{\alpha_{kj}},\qquad
\Delta_h=\sum_{j=1}^{d}D_j^{(2)}.
\]

第一坐标轴在线性编号中变化最快；未求导方向为恒等算子。构造器只验证配置，完整子类构造后才准备：`preparePlan`/`buildAxisStencil` 是实际模板阶段，`termCoefficient` 组合线性项，`applyTerm`/`assembleTerm` 分别实现 Matrix-free 与稀疏作用，`liftTerm` 保持 ghost 的仿射边界项。默认两条路径使用同一套权重。改变整体线性项系数不会篡改原导数模板的多项式证书；改变模板公式须重新声明并验证相应性质。

```matlab
grid = mdemat.data.mesh.Grid.uniform([0,1,0,1], [16,12]);
method = mdemat.common.fdm.LaplacianOperator(grid);
A = method.matrix();
v = method.apply(u);              % u 的每列是一个字段
va = method.apply(u,operation="adjoint");
```

基类在完整候选通过形状、有限性、网格和配置身份检查后才发布准备数据和矩阵；派生数学参数改变后重建缓存，作用过程中配置改变则拒绝候选。`reset` 清除派生缓存，不改数学配置。方法身份中的私有参数由派生类通过 `algorithmParameters` 明确声明。

完整 PDE 方法位于 application：`FiniteDifferencePoissonSolver`、`FiniteDifferenceReactionDiffusionSolver` 与 `FiniteDifferenceHeatSolver` 共享专用笛卡尔缓存/结果所有者，分别保留线性、非线性和演化的自然接口。`solveFiniteDifference*` 只是构造实际对象的便利入口；可直接继承具体类，修改空间方法构造、实际载荷、反应及 Jacobian 或恢复阶段。已给定的空间方法和 ODE 方法对象会直接执行，不重建成基类型。热方程的返回时刻取实际接受点，提前停止返回 PARTIAL；非线性收敛、线性真残差和边界残差分别报告。
