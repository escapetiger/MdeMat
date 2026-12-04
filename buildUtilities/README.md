# Build and verification

From a checkout in MATLAB R2025b, use:

```matlab
buildtool analyzer
buildtool test
buildtool numerical
buildtool symbolic
buildtool lowrank
buildtool package
```

Optional native acceleration is an explicit capability job:

```matlab
mex -setup C          % Select an already installed supported C compiler.
buildtool nativeTest  % Build the host kernel, then require its conformance tests.
```

Use a fresh process for rebuilding an already loaded MEX file. The native build
uses the interleaved complex API, precise floating-point flags and no external
parallel runtime. Ordinary MATLAB operation remains available without a compiler.
The package contains editable C source, and includes a host binary only when its
build record matches both current source and binary SHA-256. A source-only build
retains automatic MATLAB fallback. See [native contracts](../docs/native-acceleration.md).

The test frontend and `runTests` share `executeToolboxTests`. Unfiltered ALL includes unit, regression, numerical and explicit optional capability suites. Production statement coverage has an 80% gate with declared exclusions; unavailable required capabilities fail their capability job.

`initializeProject` updates native project membership. `verifyNativeProject` opens an independent copy, verifies paths and members, and removes only its owned copy. `verifyFemFamilies` and `verifyFemConvergence` verify the declared element and convergence catalogs. The read-only architecture scanner is `python3 buildUtilities/auditArchitecture.py --no-write`; its report output defaults to `outputs/checks/architecture.json`.

`packageToolboxArtifact` stages explicit runtime files, resources and licenses and refuses artifact overwrite. `verifyPackageArtifact` must run in a fresh MATLAB process from an external working directory. It installs into an owned temporary add-on directory and verifies cleanup. Source tests do not substitute for installed-artifact verification.

Repository docs, reference PDFs, Git metadata, tests, benchmarks and build utilities are excluded from the installed toolbox. Optional backends remain scoped rather than entering the default path. Third-party provenance and licenses retain their original source identity.

Fresh reports must bind their actual source, environment and artifact hashes. Acceptance requires the applicable numerical/lifecycle checks, reviewed Code Analyzer findings, dependency checks, reproducible measurements and independent installation results. No remote CI execution is implied by local verification.

The graphical workbench uses the same numerical entrypoints. `verifyExperimentCatalog` executes all numerical entries with explicit test data and a real postprocessing fixture, validates every normal sample configuration, and retains per-entry failures while continuing the catalog. `runExperimentWindowBenchmark` measures bounded table previews and scoped progress overhead. The ordinary unit suites include actual hidden-window ownership, configuration, export and cancellation tests; installed-artifact verification also opens the packaged window and runs an unstructured example from a foreign working directory.

当前工作台的源码检查、窗口与后处理性能测量见 `benchmarks/experimentWorkbenchBenchmark.m`；它保留首次及三次 warm 样本，校验数值和资源不变。`verifyWorkbenchInteraction(root)` 验证实际保存源码、自动刷新、错误恢复和改源停止；它只能在系统临时目录中的项目副本运行，不能修改用户工作仓库。

`verifyScientificWorkbench` 验证实际观察帧、物理解与参考、结果页和资源归还；`verifyGuiStudyControls` 验证方程／维数／研究选择、观察间隔及桌面／笔记本尺寸下的控件边界。交互计时使用 `guiStudyInteractionBenchmark(phase="after")`；完整比较范围与较慢样本见[性能记录](../docs/performance.md)。

`verifyResponsiveWorkbench(root)` 在自有临时副本中对比预热原生等待的同步/独立进程主GUI心跳、严格接受值一致性、真实取消和进程/IPC回收。它不把普通MATLAB循环错误地假定为不可重入原子操作。`benchmarks/workbenchPreviewBenchmark.m` 测量字符/列有界预览并验证原始表不变。安装验收保留原有检查，并从已安装路径实际启动独立FEM工作进程，验证外部cwd的相对导出与回收。

`mdemat.experiments` 启动 MATLAB GUI，不需要 Python/PCT。持久worker与实时接受态图使用原生MAT协议；GUI测试必须验证同PID重复运行、真实接受值、取消/关闭/崩溃及资源回收。

打包包含原生GUI、所有实际数值入口、资源和帮助；不包含独立 Web 服务或浏览器前端。Python/Node缓存、测试依赖和开发记录不进入发布。GUI性能比较保持相同数值输入、线程、图点数和同步刷新条件，分开源审查、采样、进程启动、传输、还原、渲染和导出，不用跳过实际drawnow或减少精度伪造提速。
