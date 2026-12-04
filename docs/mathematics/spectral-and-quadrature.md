# Spectral differentiation and quadrature construction

This page specifies numerical construction and ownership contracts for spectral derivatives and quadrature.

## Fourier interval and nodal differentiation

For a finite ordered interval `[a,b]`, let `L=b-a` mathematically and
`theta=2*pi*(x-a)/L`. The real Fourier mode order remains constant, then
cosine/sine pairs. Orthonormal amplitudes are `1/sqrt(L)` for the constant and
`sqrt(2/L)` for each pair. The physical derivative of order `r` uses amplitude
`(2*pi*k/L)^r` and phase shift `r*pi/2`.

`FourierBasis` stores bounds as doubles. A finite interval can have an
unrepresentable full length: `[-realmax,realmax]` is the important example.
The coordinate ratio then uses half differences, and normalization uses the
logarithm of the mathematical length. Derivative amplitudes are formed in log
scale so an intermediate normalization/frequency product need not fit. Finite
requested values are retained; genuinely nonrepresentable results produce
an explicit range diagnostic instead of normal return containing NaN/Inf.

`collocationDerivative` remains a square, full-rank nodal operator. With
`V(q,j)=phi_j(x_q)` and `Vd(q,j)=partial^alpha phi_j(x_q)`, it satisfies

\[
D V=V_d.
\]

The same positive column scale is applied to `V` and `Vd`, preserving this
equation while removing arbitrary basis units from the rank decision. If
`Vscaled*P=Q*R`, the result is `(Vdscaled*P/R)*Q'`. The pivoted QR used to
certify rank is also used to solve; no inverse or normal equations are formed.

Fourier and Hermite coefficient derivatives construct their structurally sparse
first derivative directly. Their output budgets use sparse structure instead
of requiring a dense square temporary. A zero coefficient derivative returns
the original coefficient array and the exact original spectral space,
including its projection/configuration bindings and trailing field axes.

## Quadrature construction

Closed Newton–Cotes retains equispaced nodes and signed weights. Its weights
solve the unit-interval Legendre moment equations

\[
\sum_i w_i P_j(2x_i-1)=\delta_{j0},\qquad j=0,\ldots,n-1.
\]

This replaces products and integration of cancelling monomial cardinal
coefficients. Construction is explicitly limited to 32 nodes per axis; larger
requests fail before the local solve. This is a bounded construction policy,
not an assertion that high-order equispaced quadrature is well conditioned.
The exact nine-node rational signed rule is an independent regression oracle.
One-node and collapsed-domain conventions retain their existing meanings.

Gauss–Lobatto's Newton iteration retains only the adjacent terminal Legendre
vectors. The weights are recomputed at the accepted nodes. Its mathematical
exactness remains degree `2*n-3`, with the documented midpoint extension for
one node. Existing conservative canonical construction budgets remain in force;
linear recurrence storage is not a process-memory bound.

## Mutable sample workspaces and multilevel ownership

`Integrator` keeps ordinary arrays. Values are components by points; each
derivative table is components by points by derivative components. All stored
derivative orders and nonempty Values share a component axis. Invalid complete
candidates fail before assignment. A changed node count invalidates weights and
samples; changing nodes always invalidates sampled values and derivatives.
Weights require one entry per stored node.

The explicit `nodes=` argument continues to permit sampling in a different
coordinate chart, as used by characteristic transfers. Derivative axes are
therefore not inferred from the ambient rule dimension. The signed physical
weight/geometry Jacobian convention is unchanged.

`MultiLevelIntegrator` accepts a nonempty vector of distinct Integrator
workspaces with the same immutable rule configuration. Updates prepare copies
of children directly, commit the complete replacement only after success, and
preserve the data seen by external references to old children. Failure leaves
all original children untouched. This avoids constructing a temporary parent
and empty children that would immediately be discarded.

Without extrapolation, only the finest level is evaluated; a supplied callback
now runs once on that level. Explicit level selection is unchanged. With
extrapolation, all required levels are evaluated and the existing Richardson
formula assumes an even-power error expansion and mesh halving. The class does
not infer that assumption from the rule name or certify stochastic convergence.

## Local reuse

Ordinary spectral construction reuses the validated basis samples already held
by the projection when forming its Hermitian Gram. Angular construction forms its explicit weighted Gram once. Its scalar weight update is `Weights/A`,
where `A` is the original equilibrium normalization, usually inverse surface
measure. The genuine `sqrtE`/Product function representation remains intact.
Physical Hermite evaluation constructs its unchanged polynomial family once
outside the coordinate loop.

Coefficient recovery may reuse a QR factor when Mass and Design are exactly equal in
value, numeric class, sparsity and real/complex representation. Either setter
still invalidates its own factor; equality is checked only when a missing
factor needs construction. Rectangular least squares retains its original
objective and column-only scaling policy.

Column count comparisons describe matrix shape, not mathematical well-posedness.
Numerical rank checks remain part of coefficient recovery. No global basis,
operator or factor manager is required for this local reuse.

## Coefficient derivatives and actual method ownership

`derivativeMatrix` is a one-shot analytic kernel for exact builtin basis
definitions. Inheritance alone does not certify its parent formula: a derived
recurrence can change the represented functions, domain or normalization.
For nonzero derivatives an uncertified basis receives an explicit
`UnsupportedDerivative` error instead of silently using the parent formula.

`space.differentiateCoefficients(C,alpha)` calls the actual space's protected
`coefficientDerivative` and `createDerivativeSpace` stages. The matrix has
`targetModes-by-sourceModes` axes and satisfies
`phi_target(x).'*D*C = derivative(phi_source(x).'*C,alpha)` for its declared
mathematical definition. Physical Hermite differentiation increases the target
order; a specialized space constructs its actual target with its private
parameters rather than being reconstructed as an ordinary SpectralSpace.
Zero derivative returns the original coefficients and actual space unchanged.
The package convenience function delegates to this same owner operation.

Rule point-count interpretation is family-local: OrthotopeRule expands scalar
counts to its tensor axes; sphere rules retain their angular/total-count
contracts. The resulting counts are shared by preallocation checks, workspace
estimation and actual generation. The base rule does not identify a subclass
to infer its mathematical dimensions.

A reusable `BarycentricInterpolator` declares variant-dependent mathematical
knobs with `mapParameters`. Its retained map is valid only for those values;
a change requires `clearMap`/`prepare`. Actual interpolation rows are shared
by direct evaluation and map construction. Reentry, clearing during a row
stage, or parameter mutation during construction is rejected; a failed
replacement leaves the prior valid map available. Row counters and diagnostic
flags are not mathematical parameters.
