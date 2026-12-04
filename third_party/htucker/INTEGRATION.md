# Optional htucker backend

`src/` is the complete, unmodified htucker 1.2 distribution from the
[authors' EPFL page](https://www.epfl.ch/labs/anchp/index-html/software/htucker/).
The original FreeBSD notice is preserved in `src/COPYRIGHT.txt` and `LICENSE`.
[provenance.json](provenance.json) pins the official archives and every file.
The ZIP and TAR distributions were downloaded with verified HTTPS and have
identical extracted contents. Their hashes are local identities, not publisher
signatures.

From the MdeMat checkout in MATLAB R2025b:

```matlab
setupMdeMat();
addpath('benchmarks');
result = htSeparatedOperatorStudy();
result.Summary
results = runtests('tests/optional/lowrank/TestHtPilot.m');
assert(all([results.Passed]));
```

The study checks the pinned source hashes, temporarily loads only `src`, and
restores the path and RNG. It does not execute upstream installation commands
or call `savepath`. Default MdeMat setup does not load htucker. Like the optional
TT study, this backend and its checkout examples are excluded from the default
`.mltbx` artifact; the small numeric record interfaces are included.

For direct native operations, explicitly scope the backend path:

```matlab
oldPath = path;
cleanup = onCleanup(@() path(oldPath));
addpath(fullfile(pwd, 'third_party', 'htucker', 'src'));
x = htensor({(1:3).', [1; 2], [1; 3; 2; 4]});
y = ttm(x, diag([1, 2, 3]), 1);
z = truncate_std(y, struct('max_rank', 8, 'rel_eps', 1e-10));
values = full(z);                 % explicit dense materialization
nodeRanks = rank(z);              % ranks indexed by dimension-tree nodes
physicalNorm = norm(orthog(z));   % stable native Frobenius-norm pattern
clear cleanup;
```

Add `src/examples` separately only when using the upstream examples. The core
uses MATLAB numeric arrays. Optional conversion methods `ttensor` and
`ktensor_approx` require the separate Tensor Toolbox, which is not bundled.

`mdemat.data.lowrank.snapshotHt` and `restoreHt` preserve a versioned ordinary
numeric record: ordered tree children, native-mode-to-leaf mapping, leaf bases,
transfer tensors, shape, physical axes, mode order, product metrics and source
provenance. The record importer validates tree connectivity and factor shapes
before constructing a native `htensor`; it does not trust a saved orthogonality
flag or execute a saved class name. Vectors use explicit shape `[n, 1]`, in line
with the native constructor's two-mode minimum. Loading a record requires an
explicitly activated compatible backend; absence never causes a dense fallback
or download. `maxBytes` bounds numeric payload, not whole-process peak memory.

The project study compares complex separated mode actions and weighted
compression against small independent Kronecker references. It retains a
singleton mode and a noncanonical tree and reports actual error when a rank cap
prevents meeting tolerance. The upstream `test_functions` smoke and these
bounded numerical checks do not certify every upstream method or constitute an
HT PDE or time-integration solver. MatrixFactors algorithms retain their own
two-axis contracts.
