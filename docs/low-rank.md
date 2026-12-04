# Low-rank methods

The core implements two-axis matrix factors and bounded low-rank algorithms.
Optional checkout studies use native TT and HT types without changing the core
matrix interface. Equations and component-to-code mapping are in
[mathematics/low-rank.md](mathematics/low-rank.md).

| Responsibility | Implemented entry |
|---|---|
| Optional value representation, metrics, axes, sampling and numeric snapshots | `mdemat.data.lowrank.MatrixFactors` |
| Physical weighted QR, small-core SVD and controlled truncation | `mdemat.common.linalg.weightedQr`, `mdemat.common.lowrank.compress/add` |
| Separated action without a full Kronecker matrix | `mdemat.common.lowrank.applySeparated` |
| Fixed-rank K-S-L projector splitting | `mdemat.common.lowrank.evolveFixedRank` |
| Rank-adaptive Euler/compression with optional scalar moment correction | `mdemat.common.lowrank.evolveAdaptive` |
| Selected periodic discrete-velocity transport/scattering consumer | `mdemat.application.radiation.solveLowRankTransport` |
| Independent references, time/rank studies and total evolution costs | `tests/numerical/TestLowRankDynamics.m`, `benchmarks/lowRankTransportStudy.m` |
| Optional native TT numeric records and validated import | `mdemat.data.lowrank.snapshotTt`, `restoreTt` |
| Explicit checkout TT separated-operator study | `benchmarks/ttSeparatedOperatorStudy.m`, `tests/optional/lowrank/TestTtPilot.m` |

The representation is `F = U*S*V'`, with explicit spatial and velocity axes.
Its squared physical norm is `trace(F'*Mx*F*Mv)` for fixed Hermitian positive definite
product metrics. Native dense/sparse arrays need no wrapper. Factor payload is
reported separately from metrics, operators, workspaces and reference arrays;
small-factor storage does not establish whole-program memory or runtime savings.

`Rank` denotes representation width. Materialization is explicit. Compression
reports discarded physical norm and rank-cap saturation; that estimate is not a
PDE error bound. Unitarily changed factors are compared through represented
fields and physical moments. The fixed-rank integrator avoids core inversion;
its global splitting order is one. Adaptive Euler/compression is a different
first-order method and does not claim positivity, AP behavior or stiff stability.

Tests use independent dense actions/exponentials and a separately projected
`ode45` reference, plus weighted identities, small singular values, rank changes,
physical mass and completed-step restart. Benchmark records distinguish time
error from compression effects and process snapshots from measured memory peaks.

`SeparableFunction`, `custom.kinetic.WeightedSumSpace`, `SeparableGraph` and
`common.splitting.SeparableIntegrator` express function, reconstruction,
Cartesian graph and split-execution meanings. None is an alias for numerical
low rank. Macro-micro/Hermite paths retain their own scaling, affine components,
moments and discretizations.

`mdemat.common.lowrank.weightedNorm(factors)` uses weighted QR and a small-core
norm rather than Gram squares, avoiding a cancellation-prone squared-Gram path.

## Optional native HT and TT studies

A reviewed TT subset is vendored for an explicit checkout study. Default setup
does not add it to the path, and the default toolbox artifact excludes that
vendor subset and the checkout benchmark. The installed numeric record helpers
remain callable boundaries that require an explicitly loaded compatible TT
backend. The complete official htucker distribution now supports a separate
HT study and numeric record boundary. The core matrix algorithms are independent
of both optional backend choices.

| Candidate | Verified source and scope | Current decision |
|---|---|---|
| htucker | Complete unmodified official v1.2, February 2013; original FreeBSD/BSD two-clause notice in [LICENSE](../third_party/htucker/LICENSE). Authenticated official archives, per-file hashes and source scope are in [provenance.json](../third_party/htucker/provenance.json). | Explicit native `htensor` study, tree-aware numeric records and explicit R2025b use; see [integration guide](../third_party/htucker/INTEGRATION.md). Vendor source remains outside the default path and package. |
| TT-Toolbox | [Upstream repository](https://github.com/oseledets/TT-Toolbox), pinned commit [40d0d9d](https://github.com/oseledets/TT-Toolbox/commit/40d0d9dbef4195155be52730d4f30ca2ecf7b74e), dated 2025-02-25; original [MIT license](../third_party/tt_toolbox/LICENSE). Exact unmodified source identities and selection are in [provenance.json](../third_party/tt_toolbox/provenance.json). | The `tt_tensor` subset under `third_party/tt_toolbox/src` supports the verified separated-operator pilot and numeric records. Full TT-Toolbox, tt_matrix and TT PDE integrators are outside this acceptance. |

The actual pilot applies a sum of separated mode actions to a deterministic
complex tensor, retaining an explicit singleton mode and physical-axis identity:

\[
Y=X\times_1A_1\cdots\times_dA_d
 +X\times_1B_1\cdots\times_dB_d,\qquad
\operatorname{vec}(Y)=
 \left(A_d\otimes\cdots\otimes A_1+B_d\otimes\cdots\otimes B_1\right)
 \operatorname{vec}(X).
\]

Core mode actions and native TT addition are compared with an independent,
explicitly bounded Kronecker reference. The study also checks full-index scalar
sampling, complex positive-definite product metrics, whitening/native
rounding/triangular unwhitening, a rank cap that prevents tolerance fulfillment,
malformed-record and capacity rejection, and primitive MAT/JSON restart.
The study reports error and storage scopes separately; this small study does
not establish a memory or runtime advantage.

From a checkout:

```matlab
setupMdeMat();
addpath('benchmarks');
result = ttSeparatedOperatorStudy();
result.Summary
results = runtests('tests/optional/lowrank');
assert(all([results.Passed]));
```

The benchmark verifies the selected vendor hashes before use, temporarily adds
only the source root and its `core` folder, then restores the path and RNG.
The accepted native paths are explicit core import/export, matching TT+TT
addition, the selected norm/round operations, bounded full references and
full-index scalar sampling. Other branches retained in the original vendor
files can reference omitted dependencies; see the
[integration boundary](../third_party/tt_toolbox/INTEGRATION.md).

The upstream [installation instructions](https://github.com/oseledets/TT-Toolbox/blob/40d0d9dbef4195155be52730d4f30ca2ecf7b74e/INSTALL)
describe compiled accelerators and a tt-fort submodule. This pilot uses the
reviewed MATLAB operations and does not run upstream setup.m. Class directories
resolve through their parent path. Upstream solvers, dense/canonical imports,
scalar/native-array addition, subtensor extraction, cross approximation, QTT,
Fortran, MEX, GPU and other unreviewed paths are outside the selected subset.
The default core is verified independently without optional backend paths.

## Minimal ownership and interface

The implemented studies use native `tt_tensor` and `htensor`, with ordinary
axis/mode/metric metadata beside them. Future `tt_matrix` consumers need their
own verified source and mathematical contracts. Do not introduce
TensorBase, TensorStorage, TensorBackend, a registry, or a universal operation
interface before an actual algorithm requires one. Do not make these types
subclasses of MatrixFactors or numeric-only State.

The current `compress`, `add`, `applySeparated`, `evolveFixedRank` and
`evolveAdaptive` explicitly consume MatrixFactors. They are not backend-neutral.
TT/HT time integration, tangent-space operations and invariants require their
own numerical derivation and verification; changing an input type cannot provide it.

The bounded TT and HT studies use `snapshotTt`/`restoreTt` and
`snapshotHt`/`restoreHt` in `mdemat.data.lowrank`, each with its own private concrete
record validator. These APIs introduce no adapter class or backend registry.
The optional backend studies and the core matrix algorithms require independent
mathematical and capability verification.

Keep MatrixFactors exactly two-axis, with its scalar representation-width Rank
and explicit materialization. TT has a vector of interface ranks; HT has ranks
on a dimension tree. A common scalar Rank property would obscure different
mathematical objects. No implicit matrix flattening, TT-to-HT conversion or
dense fallback is permitted.

## Hierarchical Tucker components and code

For each leaf node \(t=\{k\}\), \(U_t\in\mathbb C^{n_k\times r_t}\).
For each ordered internal node \(t=t_l\cup t_r\),

\[
U_t(i_t,\alpha)=\sum_{\beta=1}^{r_{t_l}}\sum_{\gamma=1}^{r_{t_r}}
 B_t(\beta,\gamma,\alpha)
 U_{t_l}(i_{t_l},\beta)U_{t_r}(i_{t_r},\gamma).
\]

The root has rank one and represents \(X\), with coordinates mapped back to
native mode order. These are multilinear products, without conjugating leaf
values. Hermitian adjoints enter inner products and physical norms instead.
A dimension tree is a concrete numeric record owned by this optional algorithm;
it does not require a generic data.Tree class.

| Component | Code |
|---|---|
| Ordered tree, leaf map and native factors | `htensor.children`, `dim2ind`, `U`, `B` |
| Separated action and independent reference | `htSeparatedOperatorStudy`: native `ttm`, `plus`, local `tensorProduct` |
| Product-metric whitening and stable norm | `ttm(X, whitening)`, `norm(orthog(X))` |
| Truncation and triangular unwhitening | native `truncate_std`, study local `solveModes` |
| Pure numeric boundary and tree/rank checks | `snapshotHt`, `restoreHt`, private `validateHtRecord` |

The HT study uses the same separated-action equation and column-major
Kronecker order as the TT study, with an unbalanced tree whose leaf order is
different from native and physical mode order. Non-diagonal complex metrics
exercise \(M_k=C_k^*C_k\): whiten each leaf by \(C_k\), truncate in Frobenius norm,
and unwhiten by triangular solves. Actual weighted errors determine tolerance
fulfillment; a returned native truncation estimate alone is insufficient. The
native nonorthogonal norm uses Gram contractions, so the verified pattern
orthogonalizes before measuring it.

```matlab
setupMdeMat();
addpath('benchmarks');
result = htSeparatedOperatorStudy();
result.Summary
```

The [HT guide](../third_party/htucker/INTEGRATION.md) gives direct native usage
and optional tests. This study is an algebra consumer, not an HT time integrator
or a new PDE solver.

## Mathematical contracts at the boundary

For a TT tensor with mode sizes n1,...,nd and endpoint ranks r0=rd=1,

\[
X(i_1,\ldots,i_d)=G_1(:,i_1,:)G_2(:,i_2,:)\cdots G_d(:,i_d,:),
\quad G_k\in\mathbb C^{r_{k-1}\times n_k\times r_k}.
\]

Record mode order and MATLAB column-major packing explicitly. For an operator,
row and column mode sizes would be separate; a future tt_matrix consumer cannot
treat it as a tt_tensor with a different shape label. The implemented native
HT record stores dimension-tree children, a leaf-to-physical-mode map, leaf
bases and transfer tensors; `snapshotHt` and `restoreHt` validate this metadata.
Do not infer tree or physical axes from storage order. QTT digitization and
HT/TT time evolution remain separate extensions outside the current pilot.

The recorded HT dimension tree is a full binary rooted tree of physical mode
subsets: the root contains every mode, leaves are in bijection with the modes,
and each internal node's two nonempty disjoint children union to that node.
Validate root/parent uniqueness, acyclicity, reachability, coverage, ordered
children and leaf-to-mode identity together with node ranks and core shapes.
This backend-specific metadata is exercised by the existing HT separated-action
study and native record round trips. It does not justify a generic data.Tree class or reuse of the utils.io
encoding tree; their node meanings and invariants differ. Current regular mesh
refinement recursion is not an implemented adaptive-mesh ancestry tree.

The checked TT core API is [cell2core](https://github.com/oseledets/TT-Toolbox/blob/40d0d9dbef4195155be52730d4f30ca2ecf7b74e/%40tt_tensor/cell2core.m)
and core2cell, with r-left, n, r-right core order. The older tt_tensor(cell)
constructor has multiple interpretations and must not be treated as this
unambiguous core import. Backend import validates ranks and mode sizes before
construction; raw upstream constructors do not establish MdeMat invariants.
For the checked [full](https://github.com/oseledets/TT-Toolbox/blob/40d0d9dbef4195155be52730d4f30ca2ecf7b74e/%40tt_tensor/full.m)
method, the default result is a vector; requested multidimensional shape must be
explicit. Singleton mode metadata must survive MATLAB's trailing-dimension rules.

Complex matrix conversion needs attention: F=U*S*V' contains an adjoint, whereas
the TT core contraction contains ordinary products. A two-core construction
must place the conjugation in the second core, not replace V' by V.'.

### Physical norms and complex conventions

Native Frobenius compression is not automatically compression in a physical
mass norm. Define the high-order context's ModeMetrics by

\[
\|X\|_M^2=z^*(M_d\otimes\cdots\otimes M_1)z,
\qquad z=\operatorname{vec}(X),\quad M_k=C_k^*C_k>0.
\]

Whiten each mode without forming the full Kronecker matrix:

\[
Z=X\times_1C_1\cdots\times_dC_d,\qquad \|X\|_M=\|Z\|_F.
\]

The TT pilot applies matrices to physical core indices and undoes them by
triangular solves. The HT study acts on leaf factors. An empty mode
metric means identity. Nonseparable joint
metrics are outside this contract and require a concrete future algorithm.

The existing MatrixFactors convention is different on its right axis:

\[
\operatorname{tr}(F^*M_xFM_v)
=\operatorname{vec}(F)^*(M_v^T\otimes M_x)\operatorname{vec}(F).
\]

Therefore conversion preserving its norm uses ModeMetrics
`{LeftMetric, RightMetric.'}`, with whitening factors `{Cx, conj(Cv)}`.
The matrix expression is Cx*F*Cv'. The plain transpose `.'` in the metric map
must not become `'`; for a non-real Hermitian Mv the two choices give different
norms. Independent complex-metric tests must compare the represented weighted norms
and the whitened tensor norm. This does not provide an automatic public
MatrixFactors-to-TT converter. Real diagonal weights alone cannot test this distinction.

The upstream [round](https://github.com/oseledets/TT-Toolbox/blob/40d0d9dbef4195155be52730d4f30ca2ecf7b74e/%40tt_tensor/round.m)
accepts accuracy and rank bounds. A rank bound may prevent the requested error;
record rank saturation and a verified bound/residual when available. Otherwise
mark tolerance fulfillment UNVERIFIED, not true merely because round returned.
Backend truncation estimates, physical discretization error and PDE error remain
separate. Conservation, positivity, AP properties and stiff stability need their
own solver tests.

## Persistence, activation and acceptance

The implemented TT record has `Schema='MdeMat.ttTensor'`, `Version=1`, and the
ordinary value fields `Shape`, `Cores`, `Axes`, `ModeOrder`, `ModeMetrics` and
`Provenance`. Shape and metrics follow core order; Axes lists canonical physical
names, and ModeOrder maps each core to its physical axis. The caller supplies
verified Repository/Commit/License provenance rather than asking a class name
to identify a backend revision.

`snapshotTt` exports numeric cores; `restoreTt` validates schema, float class,
finite payload, mode/core counts, rank chain and endpoints, axis identity and
permutation, Hermitian positive-definite metrics, provenance and the numeric
payload budget before its allowlisted `cell2core(tt_tensor(),cores)` call.
Metrics use numeric `[]` for identity. The payload budget covers cores and
metrics, not whole-process peak memory. Primitive persistence uses
`mdemat.utils.io.writeRecord/readRecord`; opaque backend objects and saved-class-name
dispatch are not part of the schema.

The implemented HT record has `Schema='MdeMat.htensor'`, `Version=1`, and
`Shape`, `Children`, `DimToNode`, `LeafBases`, `Transfers`, `Axes`, `ModeOrder`,
`ModeMetrics`, `Provenance`. Factor cells use native node order; shape and
metrics use native mode order; `DimToNode` maps modes to leaves independently
of `ModeOrder`, which maps modes to physical axes. Tree root is node one, every
nonroot occurs once as a child, children follow parents, and the leaf map is a
bijection. Leaf and transfer axes determine ranks, including root rank one.
Vectors retain explicit `[n,1]` shape; unsupported one-node trees are rejected.

HT provenance records Repository/Version/ArchiveSHA256/License. The numeric
payload budget also covers tree and mode metadata. Import calls only
`htensor(Children,DimToNode,LeafBases,Transfers,false)`, rebuilding the
orthogonality state rather than trusting saved claims. Sparse leaves and
finite single/double factors are retained. Metrics use numeric `[]` for identity.
The validator checks the complete payload budget before finite masks or metric
Cholesky work. Provenance in a caller's record is declared metadata; the
checkout study additionally verifies the pinned backend bytes before execution.

The pilot bounds its explicit dense reference before construction. A caller
materializing a native tensor outside this study must check output count and
bytes first; raw upstream full has no MdeMat allocation guard. Core payload,
metrics, operator data and workspaces have separate storage measures; compact
core counts are not whole-program peak memory measurements.

The selected TT sources retain their original license and bytes, with explicit
provenance and default-package exclusions. Activation is scoped to the checkout
study; an external compatible backend can instead be explicitly activated by its
owner. Neither record API downloads, installs or persists a path. An absent
backend produces a clear error when TT or HT restoration is requested.

The optional TT suite validates the actual bounded consumer and
its promised record operations. Its contracts cover asymmetric
modes, complex values, singleton metadata, single-mode real zero values, physical
weighted error, rank caps, primitive records and rejection paths. It certifies
neither whole-library compatibility nor unimplemented tensor-operator families.

The original third-party source bytes and licenses remain unchanged. Backend
provenance is recorded beside each vendor distribution; the record helpers do
not download or install source and do not persist path changes.
