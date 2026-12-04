# Problem, dimension and study workbench

Internal version remains **1.0.0**. This milestone follows the independently
accepted [responsive-workbench milestone](../outputs/checks/gui-speed-summary.json).
The complete uncommitted workspace, Git data, existing release and historical
evidence were backed up before editing. Historical results keep their source
identities; this milestone receives a separate acceptance record.

## Design

- An equation defines a problem family; spatial dimension is a navigation choice.
  Boundary conditions and initial/source data are inputs, not separate problems.
  Changing only a boundary must not implicitly change the domain, wave or diffusion tensor.
- Simulation, spatial accuracy, temporal accuracy, joint accuracy, boundary
  verification and performance measurement have distinct scientific purposes.
  Only workflows actually supported by an entry are offered.
- Consolidate the boundary-named Poisson, scalar transport and heat studies into
  `poissonStudy`, `transportStudy` and `heatStudy`. Preserve the old mathematical
  recipes as explicit data presets, with unambiguous physical `domainBounds`.
  Existing general elliptic/diffusion studies retain Neumann, Robin and mixed data.
  Specular transport retains its genuinely coupled velocity-system identity.
- Use one label/value/source-reset layout and explicit left alignment. Keep
  parameter edits local and atomic; no new manager, worker or service timer.
- Display the effective simulation interval next to observation controls.
  `plotInterval` selects uniformly spaced samples including 0 and T; `plotTimes`
  selects explicit nodes; both empty select continuous preview. Nonempty interval
  and explicit nodes conflict. Sampling never changes time steps or extends T.
- Preserve source defaults, personal files, explicit empty/default values, invalid
  drafts, fresh invocation checks, accepted clocks and checkpoint ownership.

## Implementation and acceptance

| Batch | Scope | Verification |
|---|---|---|
| 1. Inventory and baseline | All six example families, actual boundaries, dimensions and consumers; immutable before snapshot | Every original workflow/preset mapped; protected historical hashes; matching before measurements |
| 2. Observation schedule | Shared bounded pure schedule function for CLI/GUI/worker; dynamic example options | Endpoint arithmetic, tiny time units, 512-node allocation guard, conflicts, interval/explicit numerical equivalence |
| 3. Example consolidation | Three shared problem studies; precise domain/data/boundary inputs; saved-session migration | Original numerical cases/defaults unchanged under explicit mappings; nondefault boundary anchors; no guessed personal-file precedence |
| 4. Problem navigation | Equation → dimension → scientific study kind → supported workflow | Correct dimension binding; no unsupported choices, hidden capabilities or duplicate problem cards |
| 5. Parameter layout | Consistent alignment, atomic scheduling edits, effective [0,T] and requested-node information | Real desktop/laptop control bounds; valid/invalid drafts and reset; no cropped inputs or callbacks per field in a batch |
| 6. Integration | CLI/live/isolated worker observation agreement, source/default refresh and partial stops | Exact numerical oracle; accepted steps/clock unchanged; requested and unreached nodes explicit; owned resources released |
| 7. Performance | Matching real callbacks and scientific output | Three raw samples, separate profile, same problem/options; report slowdowns and unmeasured areas |
| 8. Delivery | Related tests, Analyzer, package, external fresh-process installation | Actual source/artifact identities; archive/readback before pruning superseded trials and the old plan |

## Current status

Inventory, protected backup and implementation are complete. Failed focused runs
retain their original outcomes and source identities. The subsequent independent
native measurement run passed the exact original-case, model-anchor and boundary
regressions, current catalog/help checks and CLI observation tests. These results
do not replace the final related-test and visible-window gates.

The matching GUI measurement exposed slower case selection. An independent
profile located repeated widget creation; bounded UI reuse is now frozen after
measurement. A separate parent-isolation candidate was withdrawn after a real
regression. The [performance record](performance.md) retains every workload,
including slower classification settling and the additional widgets.

The full related run exposed an old catalog-count assertion, an invalid-input
fixture that threw before reaching its target validator, and an obsolete
future-observation rejection. Their test-only repairs retain the numerical and
worker-error assertions, strengthen equation ownership coverage and check that
future requests remain unreached without extending the actual integration.
All three complete methods passed a fresh native check. The final full related
run is in progress; passed portions of failed containers do not qualify gates.

Final related-test, exact numerical regression, visible GUI, measurement and
independent installation results remain pending their actual completed runs.

The earlier native access violations and worker-startup timeout remain unresolved
limitations. Subsequent successful tests cannot establish a causal fix; diagnostic
evidence stays recoverable and failed runs do not supply acceptance gates.
