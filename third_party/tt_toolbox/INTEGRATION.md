# Optional TT pilot subset

This is an unmodified, explicitly selected MATLAB subset of
[TT-Toolbox commit 40d0d9d](https://github.com/oseledets/TT-Toolbox/commit/40d0d9dbef4195155be52730d4f30ca2ecf7b74e).
The original MIT license is in `LICENSE`; every source URL, Git blob identity and
SHA-256 is recorded in `provenance.json`. This is not a complete TT distribution.

The checkout study is explicit:

```matlab
setupMdeMat();
addpath('benchmarks');
result = ttSeparatedOperatorStudy();
result.Summary
results = runtests('tests/optional/lowrank');
assert(all([results.Passed]));
```

The study verifies these exact files before use, temporarily adds only `src`
and `src/core`, and restores the path and RNG. Default toolbox setup never loads
TT. This research subset is excluded from the default toolbox artifact. No
upstream setup, external installation, MEX, Fortran or GPU component is used.

The accepted path uses an empty native constructor plus `cell2core`, `core2cell`,
TT+TT addition for matching shapes, QR/SVD-based `norm`/`round`, explicit bounded
`full` references and full-index scalar sampling. Other branches in the original
files can reference omitted upstream functions and are outside this subset's API:
dense/canonical imports, native-array/scalar addition, subtensors, tt_matrix,
qtt_tucker, QTT, cross approximation and upstream solvers are not supported here.

MdeMat's `snapshotTt`/`restoreTt` retain numeric cores, shape, physical axes,
mode order, explicitly Hermitian positive-definite mode metrics and source
identity. They do not serialize opaque backend objects or execute a saved class
name. A caller must explicitly activate a compatible reviewed backend before
restore; missing backends never trigger dense fallback or automatic installation.
The snapshot numeric-payload budget is not a whole-process memory peak bound.

The pilot applies a complex sum of separated mode actions to a tensor with a
singleton mode. It compares against independent Kronecker contractions and
physical product norms, then whitens, rounds with native TT operations and
unwhitens by triangular solves. Ranks are vectors. The measured rank-cap-one
error is reported separately from the requested tolerance; returning from round
is not proof that tolerance was met. This does not establish a PDE error bound,
positivity, AP properties, HT support or TT time-integration support.
