# Geometric query contracts

`common.geometry.intersectSegments` accepts paired columns of finite real
endpoints in dimension at least two. Its output contains only the accepted
intersection columns, with a logical mask identifying their input columns.
Every pair uses its own symmetric physical-distance tolerance; another
large pair does not change a small query's classification.

For segment directions $v_1,v_2$ with lengths $\ell_1,\ell_2$, the regular
intersection solve uses normalized directions:

$$
[v_1/\ell_1,-v_2/\ell_2]\begin{bmatrix}s\ell_1\\t\ell_2\end{bmatrix}
=p_3-p_1.
$$

The closest points must agree within the distance tolerance and belong to
both closed segments. Their midpoint is evaluated as $Y_1/2+Y_2/2$ so two
large finite equal coordinates do not overflow while being averaged.
Segment differences/lengths outside the representable range raise
`mdemat:geometry:UnrepresentableSegments`. Coincident nontrivial segments
and positive-length collinear overlaps have explicit diagnostics; the API
does not silently choose one point from infinitely many intersections.

`common.geometry.matchPeriodicFaces` is a nonmutating search for translated
boundary faces of a simplex mesh. It considers nonzero shifts $k\odot L$
with $k_j\in\{-1,0,1\}$. A sorted candidate coordinate narrows the search;
the final criterion remains Euclidean distance. Vertex matches must be
unique and injective, and face pairing must be one-to-one and reversible.
Topology and candidate-check budgets fail explicitly before unbounded
search work. `mesh.setPeriodicity(record)` validates and commits the
returned definition and maps as a separate operation.
