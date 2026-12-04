# Matrix-factor dynamics and the slab transport example

The optional matrix representation is $F=USV^*$, with $U\in\mathbb C^{n_x\times r}$,
$S\in\mathbb C^{r\times r}$, $V\in\mathbb C^{n_v\times r}$. Arrays outside this
consumer continue to use ordinary dense/sparse MATLAB storage. `Rank` denotes
factor width. Dense expansion is explicit (`materialize`); `StoredEntries`
counts factor payload, not metric/operator/workspace storage.

## Physical metric, algebra and operator action

For fixed Hermitian positive definite $M_x,M_v$,

$$
\|F\|_M^2=\operatorname{tr}(F^*M_xFM_v),\qquad
U^*M_xU=I,\quad V^*M_vV=I.
$$

`common.linalg.weightedQr` uses $M=C^*C$ and an ordinary QR of $CU$;
`compress` takes the SVD of the small core $R_xSR_v^*$. It selects $k$ with
$\sqrt{\sum_{j>k}\sigma_j^2}\leq\max(\varepsilon_a,\varepsilon_r\|F\|_M)$.
A binding rank cap may prevent that inequality: the report explicitly records
`ToleranceMet=false` and the discarded norm. No inverse of $S$ is formed.

Finite factor entries alone do not guarantee representable weighted QR or
intermediate products. Before QR, `compress` makes two fixed sweeps of
binary column-scale moves, transferring each accepted scale into the
corresponding core row/column. A move is accepted only when both candidate
arrays stay finite and no nonzero real or imaginary component disappears.
This handles common positive/negative factor gauges and mixed column scales
without one global normalization that could erase an entire small mode.

The small core is contracted as either $(R_xS)R_v^*$ or $R_x(SR_v^*)$.
Logarithmic component-size estimates choose an intermediate range, and a
nonfinite result triggers the other association. If neither is finite,
`mdemat:lowrank:UnrepresentableCore` is explicit. Standalone `weightedQr`
reports `UnrepresentableFactorization` when metric whitening overflows,
erases a complete nonzero column, or cannot produce finite factors.
Compression can rescue some such gauges by moving their scale into $S$;
it does not claim arbitrary-gauge exact arithmetic. The reported SVD tail
excludes multiplication, orthogonalization and floating roundoff errors.

For $\mathcal A(F)=\sum_\ell A_\ell F B_\ell^*$,
`common.lowrank.applySeparated` forms factors $[A_\ell U]$,
$\operatorname{blockdiag}(S,\ldots,S)$ and $[B_\ell V]$, then recompresses.
The algorithm does not build a global Kronecker matrix or full phase-space field.
Independent tests may build those small dense references explicitly.

`utils.array.unfold/fold` are ordinary array views with declared logical
axes, not a tensor object hierarchy. Unfolding moves the selected axis to
rows and flattens the other axes in their original column-major order;
folding is its inverse. Dense zero axes and trailing singleton axes retain
MATLAB's storage convention. A native sparse matrix with declared shape
`[m,n,1,...]` stays sparse: modes one/two use the matrix/nonconjugate
transpose, while a trailing singleton mode becomes the sparse row vector
of its column-major entries. Folding a sparse matrix to a genuinely
multidimensional target raises `mdemat:linalg:SparseTensorShape`; callers
must request `full` explicitly if that dense tensor is intended.

## Fixed-rank time evolution

`common.lowrank.evolveFixedRank` integrates the projected equation

$$
\dot F=P_FG(t,F),\quad
P_FG=UU^*M_xG+GM_vVV^*-UU^*M_xGM_vVV^*.
$$

One K-S-L step freezes the indicated orthonormal factors and integrates

$$
\dot K=G(t,KV_0^*)M_vV_0,\quad K_1=U_1\widehat S,
$$
$$
\dot S=-U_1^*M_xG(t,U_1SV_0^*)M_vV_0,\quad S(t_n)=\widehat S,
$$
$$
\dot L=G(t,U_1L^*)^*M_xU_1,\quad L(t_n)=V_0\widetilde S^*,
\quad L_1=V_1S_1^*.
$$

Weighted QR supplies each reorthogonalization. Each subproblem uses RK4 over
the original step interval. The composition has **first-order splitting**;
fourth-order substeps do not make the projected evolution fourth order.
The method avoids division by small singular values. It does not claim general
mass, positivity, energy or asymptotic-preserving invariants.

## Rank adaptation and restart

`common.lowrank.evolveAdaptive` is an explicit Euler step $F+hG$, followed by
weighted compression. This is a distinct first-order retraction method.
The raw represented sum uses

$$
U_E=[U,U_G],\qquad S_E=\operatorname{blockdiag}(S,hS_G),\qquad
V_E=[V,V_G].
$$

One weighted QR/small-core SVD compression acts on these factors. There is no
intermediate zero-tolerance recompression of the sum. The scalar target below
is evaluated from this uncompressed represented sum, using binary factor-gauge
balancing and the range-aware small-core contraction. It does not expand $F+hG$.
`RepresentationChangeBounds` records each compression norm plus any subsequent
moment correction; the computed SVD tail excludes floating arithmetic and is
not a bound on time discretization or the full PDE solution error.

For explicit vectors $\ell,r$, set $a=U^*\ell$, $b=V^*r$. The scalar
functional is $\ell^*Fr=a^*Sb$. The generic evolution accepts
`leftMoment=ell,rightMoment=r,preserveMoment=true`; without supplied vectors
it records no inferred mass. Radiation supplies $\ell=h_x\mathbf1$ and
$r=w$. The small-core correction

$$
\Delta S=\frac{(m_{\rm target}-a^*Sb)ab^*}{\|a\|^2\|b\|^2}
$$

restores that one scalar moment. A subspace that cannot represent a nonzero
required correction causes an explicit error. This correction does not restore
pointwise positivity. The unit vectors $a/\|a\|$, $b/\|b\|$ and binary norm
exponents form the correction without sequentially dividing a tiny scalar by
a large norm before a compensating small norm. A nonrepresentable core or an
unresolved final correction raises a numerical diagnostic.

The floating verification scale is computed from the contraction operands, rather
than $\max(1,|m_{\rm target}|)$. Specifically the implementation estimates
roundoff using a dimension factor times
$\epsilon\|a\|_2\|S\|_F\|b\|_2$, with range-safe logarithms and a floor only at
the smallest positive floating value. It is a computed roundoff estimate,
**not** an interval certificate or a new user-defined physical tolerance.
It is an acceptance guard, not a per-step allowance for moment drift: every
nonzero computed defect triggers the core correction when the retained
functional is nonzero. Adding the correction and checking the result remain
floating operations, not exact constraint arithmetic. An exactly zero defect
needs no correction; an unresolved zero functional within the roundoff guard
does not cause a spurious lost-subspace failure. Small feasible compression
defects are therefore not deliberately accumulated over a conservative trajectory. The target
remains the actual represented Euler sum, so a nonzero RHS moment still changes
the target; preservation does not impose a constant moment on arbitrary flows.
`TargetScalarMoments`, signed `MomentDefects`, `MomentTolerances` and
`MomentToleranceMet` expose the target, final independent contraction and
its acceptance. `AllMomentTolerancesMet` aggregates the actual comparisons;
without `preserveMoment`, a failed moment comparison does not abort evolution.
The original `CompressionToleranceMet` continues to describe truncation only:
a feasible moment correction can make the total representation change larger
than the truncation threshold. Tiny, zero and complex moments use these same
equations and supplied covectors.

`MatrixFactors.snapshot/fromSnapshot` stores a versioned
plain numeric record. Restart occurs at completed Euler steps and reconstructs
fresh factors/metrics rather than loading a handle graph.

## Selected kinetic problem and equation-to-code map

`application.radiation.solveLowRankTransport` solves periodic slab transport
with nondimensional total speed/scattering inputs:

$$
\partial_t f+v\partial_x f=\nu(\rho-f),\qquad
\rho_i=\frac{\sum_jw_jF_{ij}}{\sum_jw_j},\quad w_j>0.
$$

For cell width $h_x$, it uses $M_x=h_xI$, $M_v=\operatorname{diag}(w)$ and

$$
\dot F=-D_-F\operatorname{diag}(v^+)
       -D_+F\operatorname{diag}(v^-)
       +\nu F\left(\frac{w\mathbf1^T}{\mathbf1^Tw}-I\right),
$$

where $(D_-u)_i=(u_i-u_{i-1})/h_x$ and
$(D_+u)_i=(u_{i+1}-u_i)/h_x$, with periodic indexing. The `left`/`right` cell
arrays in that function correspond to those three terms in order. The method
reports spatial order one. The Euler monotonicity bound
$\Delta t(\max_j|v_j|/h_x+\nu)\leq1$ applies before compression; a compressed
solution has no general positivity guarantee and this is not an AP scheme.

`tests/numerical/TestLowRankDynamics.m` separates small-singular-value evolution,
comparison with independently projected `ode45`, rank growth/drop, numeric
restart and transport comparison with a dense matrix exponential. Space, time,
quadrature, rank truncation and operator approximation remain distinct errors.
