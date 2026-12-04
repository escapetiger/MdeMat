# Basis functions, coefficient recovery and quadrature

A basis has values `B(i,q)=phi_i(x_q)`. Coefficients have modes on the first
axis; the represented field is `C.'*B`. The transpose here does not conjugate
coefficients. Inner products conjugate the test basis explicitly:

\[
G_{ij}=\sum_q w_q\overline{\phi_i(x_q)}\phi_j(x_q),\qquad
b_i=\sum_q w_q\overline{\phi_i(x_q)}u(x_q).
\]

Numeric bases are `data.function.Function` representations. Values and
coefficients are ordinary arrays; synthesis does not introduce a generic
Approximator object. `common.integrate.weightedGram(B,w)` constructs G, and
`common.integrate.sampleToMoments(samples,B,w)` constructs b. Samples have
points on the first axis and retain trailing field axes; the moment helper
also accepts a single-field vector in either orientation.

The actual space owns coefficient recovery: `Element` and `SpectralSpace`
provide `solveMoments`/`projectSamples` and their declared `solveFunctionals`;
`Element.interpolateSamples` or a declared nodal space's `fitSamples` uses its
actual sample design. For D(q,i)=phi_i(x_q), a square full-rank design gives
interpolation; a tall full-column-rank design gives unweighted least squares.
Modal moments are not nodal samples and must not be fitted as point data.
Standalone matrix recovery uses `common.linalg.factorLeastSquares` and
`solveLeastSquaresFactor`, preserving arbitrary trailing field axes. Column
scaling preserves a tall least-squares objective; row equilibration is limited
to square equations so it does not silently change that objective.

Basis bindings are read-only; construct another space for a different basis.
Explicit numeric Mass/Design injection invalidates the corresponding
space-owned QR factor, with exact equality required before factor sharing.
Rank failure is diagnosed when the operator is first solved. No absolute
mode cutoff is applied to the Gram or design: scaling a basis changes its
units without deleting small valid modes. Positive quadrature weights and
full column rank imply positive definiteness; signed quadrature is retained
and does not imply a positive norm.

## Polynomial interpolation on arbitrary distinct nodes

`common.interpolate.barycentricWeights(x)` returns weights proportional to

\[
 w_i=\frac{1}{\prod_{j\ne i}(x_i-x_j)}.
\]

For distinct finite real floating-point nodes, the polynomial has degree less
than their count and reproduces the supplied node values. With weights from
these **same ordered nodes**,
`barycentric(x,w,samples,queries)` evaluates

\[
 p(q)=\frac{\sum_i w_i f_i/(q-x_i)}{\sum_i w_i/(q-x_i)}
 \quad(q\ne x_i),\qquad p(x_i)=f_i.
\]

A common nonzero weight multiplier is immaterial; arbitrary nonzero weights
generally define a rational function and are not a valid polynomial input.
Exact hits return the node sample directly. Nearby unequal queries are not
rounded to hits with a broad tolerance. Signed/logarithmic setup avoids
intermediate product overflow; unrepresentable relative weights or unresolved
nodes are explicitly rejected, never clipped to zero. This does not remove
node conditioning or the Runge phenomenon.

`barycentricMatrix(x,w,queries)` returns the same interpolation map for
explicit reuse. Complex samples and trailing field axes are preserved, with
queries on the first output axis. `barycentric` bounds row workspace through
`maxWorkBytes`; `barycentricMatrix` bounds retained matrix plus visible row
workspace through `maxBytes`. These budgets exclude inputs and MATLAB's
native allocator/scratch overhead. A fixed-query matrix trades storage and
setup for repeated application; neither interface requires an interpolator
class.

`CardinalKernelBasis` is the positive distance kernel

\[
 a_i=\prod_{j\ne i}\lVert c_i-c_j\rVert^{-1},\qquad
 \phi_i(x)=\frac{a_i/\lVert x-c_i\rVert}{\sum_j a_j/\lVert x-c_j\rVert}.
\]

It is cardinal at its distinct nodes and is a partition of unity, but it is
not polynomial Lagrange interpolation. Distances and weights are normalized
in logarithms. Read-only `LogWeights` is authoritative; the convenience
`Weights=exp(LogWeights)` may contain underflowed zeros. Numerical records
must reconstruct/verify this identity from nodes rather than floor weights.

Integration rules are immutable configurations. `measureInfo()` declares the
measure and whether composite subdivision has meaning. A rule's finite
signed weights are a quadrature functional, not an error bound or accuracy
certificate. Tensor point counts are scalar-expanded or supplied as one
finite integer per axis; generation checks a workspace budget before tensor
or canonical dense allocation. `generate(...,maxBytes=...)` can explicitly
change that budget. `SeparableFunction(...,maxOutputBytes=...)` separately
bounds its potentially much larger mode-by-point output.
For Cartesian input, each factor accepts `d-by-s1-by-...` samples. Its point
count is `numel(batch)/d`; the last factor's flattened sample index runs
fastest. Every shape and the checked product of these counts are validated
before any factor evaluation. The output budget uses 16 bytes per potential
complex double value; it does not claim to bound factor scratch space or
process peak memory. Empty products return an empty value without evaluating
the factors. A changed recurrence or coordinate stage declares its own
`mathematicalContext`; a parent type is not a measure/normalization proof.

`Integrator` owns mutable samples. `setData(nodes,weights)` validates a whole
replacement before committing and clears stored values/partials. Existing
node assignment also clears those caches. `copy` owns independent numeric
buffers while sharing the immutable rule. Multilevel setup and sample updates
prepare every replacement level before committing. Richardson extrapolation
requires an even-power error expansion and successive halving; it is not a
certified estimator for arbitrary integrands or rules.

Seeded Monte Carlo generation uses one local stream for the complete rule and
advances it across axes, leaving the caller's global RNG unchanged. The
orthotope rule retains its tensor-of-axis-samples convention: `prod(np)`
output points are not that many independent joint draws. Unseeded rules
consume the ordinary caller RNG. Sphere samples use normalized Gaussian
directions and the physical surface measure; a collapsed zero-sphere has
one unit of point mass. Lebedev's supported signed rules remain valid
quadratures, while norm/error owners must require positive weights.

For probabilist's Hermite modes, let

\[
z=v/\sqrt T,\quad h_n(z)=\operatorname{He}_n(z)/\sqrt{n!},\quad
M_T(v)=\frac{e^{-z^2/2}}{\sqrt{2\pi T}},\quad b_n(v)=M_T(v)h_n(z).
\]

The Gaussian rule integrates the probability measure
`dmu=M_T(v)dv=M_1(z)dz`. Hence

\[
\int\overline{b_m}b_n/M_T\,dv
=\int\overline{h_m}h_n\,d\mu=\delta_{mn}.
\]

Temperature rescales nodes without multiplying probability weights by another
Jacobian. This global measure cannot be subdivided into finite boxes by
`MultiLevelIntegrator`. Physical weighted Hermite contractions must combine
Gaussian factors before multiplication; explicitly storing `w/M_T^2` can
overflow even when the contraction is finite.

`GaussHermiteRule.standardData(N)` returns standard nodes, probability weights,
log probability weights, and `WeightedBasis(n+1,q)=sqrt(w_q)*h_n(z_q)` for
`n=0:N-1`. Probability weights may underflow; log weights and the weighted
matrix retain the contraction information. Stable Gaussian Hermite functions
`psi_n=sqrt(M_1)*h_n` yield the Christoffel formulas

\[
 C_{nq}=\frac{\psi_n(z_q)}{\sqrt{\sum_{k=0}^{N-1}\psi_k(z_q)^2}},\qquad
 \log w_q=\log M_1(z_q)-\log\sum_{k=0}^{N-1}\psi_k(z_q)^2.
\]

`HermiteBasis.maxwellValues(v,T)` evaluates the physical `b_n` without first
forming an underflowed Maxwellian and a huge polynomial. The general direct
basis still describes `h_n`, preserving existing `Product(E,M)` metadata.

For normalized modes the explicit `derivativeOrder=k` option returns
\[
 \partial_v^k b_n=(-1)^k T^{-k/2}\sqrt{(n+k)!/n!}\,b_{n+k}.
\]
The output still contains the original modes `n=0:MaxDegree`. For unnormalized
`M_T*He_n`, the rising-factorial ratio is absent. The private recurrence keeps
an integer binary scale per point, combines temperature/factorial/Gaussian
logarithms before writing each requested mode, and never changes previously
written lower modes. This retains representable high-degree values even if a
Gaussian seed or an explicit derivative prefactor would underflow/overflow.


Polynomial derivatives use the differentiated three-term recurrence, including
endpoints and all nonnegative orders. Fourier derivatives retain physical
interval scaling and the real ordering `0,cos(1),sin(1),...`.
Normalized spherical harmonics use MATLAB's normalized associated Legendre
kernel before overflow; its `norm` convention already cancels the
Condon–Shortley phase. Unnormalized modes apply that phase cancellation
explicitly. [MATLAB's normalization definitions](https://www.mathworks.com/help/matlab/ref/legendre.html)
fix the sign and scale; an independent degree addition theorem and low-degree
Cartesian modes check the result. No spherical pole derivative is invented.

Numeric function representations, including recurrence bases and the compiled
orthogonal/interpolation bases, live in `data.function`. Spectral transforms,
physical Hermite contractions and global spectral-space algorithms belong to
`common.spm`; coefficient projection belongs to the actual FEM/SPM/kinetic
space. Shared QR recovery lives in `common.linalg`, weighted Gram/moment
contractions and quadrature in `common.integrate`, and polynomial interpolation
in `common.interpolate`. A global spectral space directly composes its basis, domain, measure and
projection, rather than wrapping a local finite element.

Symbolic generation is an optional authoring facility in `common.symbolic`.
It uses iterative exact recurrences and exact factorial normalization.
`data.function.SymbolicFunction` stores only Variables/Expressions and their
definition identity; it is not a numerical Function and owns no Handles cache.
`compileFunction` returns an independent trusted-author record.
Replacing Expressions leaves an existing record intact but makes it stale for
joint use with the new definition; `saveFunction` checks the association.
`loadFunction` validates a complete candidate and exact fixed-basis prototype
before returning it, without partially changing the caller's prototype.
Author metadata stores definitions and compile settings; executable handles are
recompiled from the trusted definition rather than restored from a saved handle.
Trusted symbolic MAT filenames accept char or string, add `.mat` explicitly,
and require `overwrite=true` or `createDirectory=true` when appropriate. Numeric runtime resources keep the
existing allowlisted portable expression schema and require no Symbolic
Math Toolbox. No global unbounded basis or quadrature cache is introduced.

## Ganapol integration and finite-angle references

The benchmark's [gaussint](../../third_party/ganapol/utils/gaussint.m) is an
oriented integral. For distinct finite endpoints, generate positive-measure
Gauss nodes and weights on `[min(a,b),max(a,b)]`, then compute

\[
 Q_{a,b}[f]=\operatorname{sgn}(b-a)\sum_q w_q f(x_q).
\]

Reversing endpoints therefore reverses the result, including complex or array
valued integrands. At `a==b`, the wrapper returns scalar double zero without
calling the integrand; its unknown output shape is not inferred by sampling.
Input-domain validation still precedes that return. The underlying
[gausslegd](../../third_party/ganapol/utils/gausslegd.m) retains its separate
positive-measure contract: descending intervals and a zero-length normalized
rule are rejected. This distinction repairs the negative-coordinate first
segment of [cifft](../../third_party/ganapol/utils/cifft.m) without changing its
Fourier normalization. [The oriented-integration tests](../../tests/numerical/TestGanapolOrientedIntegration.m)
cover the actual default grids, polynomial and complex integrals, and the zero
interval convention.

For the positive-scattering P3 branch of
[ganapolReference](../../third_party/ganapol/ganapolReference.m), let the original
30-angle Gauss weights sum to two, `q_i=sqrt(w_i/2)`, `D=diag(mu)`, and
`P(i,l+1)=P_l(mu_i)`. The full finite-angle scalar resolvent is

\[
 K=\operatorname{diag}(q)P\operatorname{diag}((2\ell+1)f_\ell)
 P^{\mathsf T}\operatorname{diag}(q),\quad A=I-cK,\quad
 g_N(k)=q^{\mathsf T}(A+ikD)^{-1}q.
\]

For the tested phase `f=[1,.5,.3,.2]` and `0<c<1`, exact Legendre Gram
integration makes A positive definite. With `A=L L^T`, the symmetric matrix
`L^{-1} D L^{-T}` has reflected poles `+/-s_j`. Pairing the squared projections
of `L^{-1}q` gives weights beta_j and, for positive radius,

\[
 g_N(k)=\sum_j\frac{\beta_j}{1+k^2s_j^2},\qquad
 \phi_{3,N}(r)=\sum_j\frac{\beta_j e^{-r/s_j}}{4\pi s_j^2r},\qquad
 \phi_{2,N}(r)=\sum_j\frac{\beta_j K_0(r/s_j)}{2\pi s_j^2}.
\]

These kernels include the full finite-angle uncollided contribution. They
must not be combined silently with the separate exact-ballistic `c==0`
branch. [The P3 spectral tests](../../tests/numerical/TestGanapolP3SpectralReferences.m)
check four-moment/direct-angle equivalence and the public radial results.
The cylinder's 32-point outer projection is compared with the same
projection of the exact finite-angle spherical kernel; the K0 sum represents
the full-line projection instead. Their errors are distinct. Fixed-parameter
Fourier regressions do not certify continuous-angle convergence or accuracy
uniformly near the source. Execution reports remain separate from these
mathematical definitions.

## Symbolic construction stages

The common symbolic orthogonal-polynomial base validates shared settings but
does not invoke overridable initialization or recurrence generation while the
leaf constructor is incomplete. Builtin Legendre, Chebyshev and Hermite
constructors establish their complete definition and generate at the end.
A derived definition establishes its own private parameters and explicitly
calls the protected `computeExpressions` stage once. Compilation continues to
consume the resulting trusted expression snapshot; it does not reinterpret
the leaf as its parent or load saved handles as current mathematical truth.
