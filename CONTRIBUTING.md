# Contributing

Read the [architecture](docs/architecture.md), [six-layer standard](docs/standards.md) and the affected [mathematical contract](docs/mathematics/README.md) before changing an algorithm.

Use concrete method classes for algorithms with configuration, accepted state or reusable caches. Specialize actual protected numerical stages; keep acceptance, validation and resource ownership in the owning base class. Independent numerical operations remain functions. A new abstraction needs a mathematical invariant, a real consumer or an explicit resource lifecycle.

Make bounded changes and update native help, mathematical formulas and stage-to-code mappings together. Preserve array layouts, conjugation, measures, residual meanings, time histories and checkpoint schema contracts. Do not overwrite unrelated work or hide failures by reducing precision, filtering a required suite, weakening assertions or suppressing warnings globally.

Run affected mathematical and lifecycle tests, then the appropriate complete gates:

```matlab
setupMdeMat
runTests
runTests(Suite="all")
buildtool analyzer
buildtool package
```

The full suite requires Symbolic Math Toolbox and the explicitly scoped HT/TT backends. See [test options](tests/README.md) and [build entrypoints](buildUtilities/README.md). Use a fresh MATLAB process after changing class definitions or when verifying an installed artifact from an external working directory.

Keep verification attributable to the exact source and artifact tested. Reports must distinguish PASS, FAIL and NOT RUN, retain failure causes, and describe optional capabilities and scientific limits. Local results do not imply remote CI execution. Record performance only for reproducible workloads with the same equations, precision and measured scope; use the [performance guidance](docs/performance.md).

Repository `docs/` and reference PDFs are excluded from the installed toolbox. Callable API tutorials under `toolbox/doc/` and complete numerical examples under `toolbox/examples/` are part of the public distribution. Put problem setup, experiments and result export in examples; documentation explains and calls those entries. An example must not load its implementation from doc. See the [experiment interface](docs/examples.md) and [public example inventory](docs/examples.csv).
