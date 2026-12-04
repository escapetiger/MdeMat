# MdeMat 1.0.0 用户指南

本目录提供短 API 教程及真实阶段派生示例。应用计算主体位于 `examples`，按 ODE、椭圆、双曲、抛物、等离子体和辐射输运组织，不需要从 doc 加载算例实现。

## Scientific Workbench (English GUI)

```matlab
app = mdemat.experiments();
app.chooseFamily("parabolic");
app.selectExample("heatExample");
app.enterExperiment();
app.setParameters(struct('plot',true,'resolution',32, ...
    'finalTime',.2,'dt',.01,'plotInterval',.05,'plotTimes',[]));
app.selectSettings("display");
% run = app.runSelected();
% app.showCapturedFrame(1); % review retained accepted data without rerunning
% app.close();
```

The native English interface requires full MATLAB R2025b; Python, PCT, Node and browsers are not required.
The callable wrapper is [ExperimentWindow](ExperimentWindow.m). After updating shared classes or installing a new package,
start in a new MATLAB process to avoid retaining loaded older definitions.

Choose a mathematical family, equation, spatial dimension and study type. Read its equation, purpose, scope and sample before entering the
experiment page. Boundary conditions and initial/source data are inputs within the same equation; simulation and accuracy
have separate study types. One problem can offer multiple actual algorithms; selection and sample loading never run mathematics.
The page separates **Workflow → Settings → Results**. General contains execution/output controls; Algorithm contains
mesh, method, step size and CFL; Physics contains domain/model values; Study contains final time and refinement/reference
sequences; Display shows the effective [0,T] and observation schedule; Advanced contains worker/rendering resources and other declared records.

The selected semantic group shows typed controls for its named `options`, including structured records.
Editing a value makes it explicit; untouched inputs follow the current personal-file value or adjacent source default.
There are no separate Research or Advanced JSON stores, execution-mode switch or per-row inclusion column.
Samples are examples, not defaults. Switching groups preserves edits. Numeric arrays and structured data use the
supported plain-data syntax; inputs do not execute expressions, constructors or callbacks.

Continuous preview follows the latest accepted state, default 20 FPS / 100% drawing budget. Lower the drawing budget for
throughput, or disable live plotting and inspect results later. First-frame setup is measured separately. Actual FPS depends
on accepted steps and sampling/rendering costs; short problems are not slowed to manufacture an animation.

Under Display choose Continuous, Every interval or Specified times. `plotInterval` generates 0, Delta t, ..., T,
appending T when needed; `plotTimes` gives explicit nodes. Nonempty values are mutually exclusive; both empty select
continuous preview. The same options and schedule resolver serve CLI and GUI, with the effective [0,T] and node count
shown before running. Nodes beyond T are reported as unreached, not used to extend the run. Display samples use a declared temporal
representation when the owner supports it; otherwise the first available accepted endpoint is shown with its actual
physical time. Observation never changes the numerical time step. Review retained frames without solving again.

Limits are 512 requested times, 512 retained frames over the entire run and 128 MiB cumulative WHOS packet storage.
Exceeding a display-retention limit reports a diagnostic while mathematics continues. This is not an OS peak-memory limit.
The observation schedule is shared by the original entry and GUI; host frame-rate and point budgets only bound display work.

One physical view uses one independent Figure, with the real mesh and independent DG traces. Static geometry/artists are
reused, and only the selected variable/component/kinetic direction is sampled. The point budget bounds display work rather
than the mesh, error integration or exported coefficients. Camera changes preserve physical coordinates. Expand-only axis
ranges show actual decay; Auto retains the original per-frame policy. CLI and GUI share the same scientific styles.

One-dimensional curves overlay genuine model references; multidimensional references are separate views. Analytic,
semidiscrete, numerical fine-reference and angular-quadrature meanings remain distinct. Postprocessing uses retained plain
values; it never reruns a PDE or executes model callbacks. Errors use actual scales and references, and true zero errors stay zero.

A time-tagged numerical reference is drawn only at its recorded time, never borrowed by earlier observations.
CLI accuracy studies animate only the last primary case; control/fine-reference solves do not open extra live windows.
Convergence figures still summarize all measured cases. Cached reference data do not invent an accepted trajectory.

**Plot result view** opens a retained terminal view. When a saved node is selected, **Export figure** exports that node,
not a substituted final solution. Hidden exports preserve caller Figures. Scientific exports provide exact MAT/CSV tables,
measured time/memory and a compact DisplayCapture report with requested/accepted times, outstanding nodes and limit
information. Full raw accepted MAT is an explicit advanced export and includes captured packets in time-node mode.
Inspection records are not resumable checkpoints; sampled maximum memory is not the true OS peak.

Visible experiment pages prewarm one reusable dedicated MATLAB process without running an example. Readiness and actual
PID are shown; the initial initialization cost remains. Hidden windows/category browsing are lazy. One service timer handles
IPC, frames, throttled progress and source checks; numerical work stays off the GUI event thread. Safe stopping preserves
actual accepted work. Closing releases only owned worker/live-plot/timer resources; requested independent result Figures
own their lifetimes. Shared/private/resource/native changes require **New session**, preserving parameters without clearing
the caller's classes or workspace. Default JSON changes are refreshed without restarting algorithm classes.

## Default options, personal files and workbench sessions

Typed named arguments in each entry define accepted names/types; the adjacent `<entry>.options.json` is its authoritative
default data. The workbench reads the same files without running the mathematical model. Resolution order is:

```text
adjacent source defaults < personalized configFile data < explicit named/edited options
```

**Options file...** under General selects a JSON options object or OPTION-only `.txt`/`.cfg` file. **Clear file** removes
that selection while retaining other explicit edits. Files use public names, not internal Scheme names. They contain data
only: no callbacks, constructors, validators, nested configuration loads or MATLAB path directives. Unknown keys, invalid
types/shapes and known incompatible combinations fail before the run; mathematical owners validate further constraints.
JSON does not evaluate MATLAB expressions. Text files use the existing restricted literal/arithmetic reader.

```matlab
root = mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples','parabolic'));
preset = string(tempname) + ".json";
mdemat.application.experiment.writeOptions(preset,struct('method',"h1", ...
    'degree',2,'resolution',24,'finalTime',.2,'dt',.01));
r = heatExample(configFile=preset,method="fdm",degree=[]);
r.Details.Options                 % effective options, origins and file hashes
```

The explicit FDM choice wins even though it equals the source default; `degree=[]` clears the file's FEM degree.
Missing and empty are different. File-supplied output/reference paths resolve relative to that file's directory; explicitly
supplied relative paths keep the caller's working-directory meaning. The file size limit is 1 MiB. Use `writeOptions` and
`formatOptionsJSON` when exporting rectangular cells or allowed positive infinity (`"Inf"`), rather than flattening layouts
or encoding infinity as JSON null. Native MATLAB method objects remain supported where declared, outside data presets.

**Export options** (`app.exportOptions(file)`) writes a reusable plain preset containing reviewed file values and explicit
options, without `configFile` or GUI execution settings. It keeps output/reference destinations stable with absolute paths.
**Save session** (`app.saveConfiguration(file)`) saves the example, explicit options/file selection, threads and display
settings; **Load session** restores this workbench setup. It refers to the personal file by path instead of embedding it.
Supported old sessions are imported once into flat options; new saves use the current layout. Neither file resumes a solver.

Source/default and personal-file edits are detected while idle. **Refresh source** applies them immediately: unedited
values follow the saved data, explicit values remain. Active source/default changes request safe-boundary cancellation.
Personal-file identity is checked at queue/invocation; afterward the run uses frozen file values. Later file edits require
review before the next invocation and do not replace the current coefficients. Preset/session exports, scientific reports and resumable solver checkpoints
retain separate purposes. Internal `Config` and `Scheme` contracts remain available to model authors; see [Configuration](Configuration.m).

## 命令行研究

源码 checkout 先执行 `setupMdeMat`，安装版直接使用其命名空间。只添加所选问题目录：

```matlab
root = mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples','elliptic'));
r = ellipticStudy(experiment="space",meshType="unstructured");
r.Tables.Accuracy

addpath(fullfile(root,'examples','parabolic'));
s = diffusionStudy(experiment="space");
t = diffusionStudy(experiment="time");
j = diffusionStudy(experiment="joint",couplingExponent=1);
b = diffusionStudy(experiment="boundary",dimension=2);

addpath(fullfile(root,'examples','hyperbolic'));
h = manufacturedBurgersStudy(experiment="boundary");

% Nonuniform Cartesian SL-DG; scalar or per-axis power grading.
g = transportStudy(boundary="periodic",method="sldg",dimension=2, ...
    meshGrading=[1.5,1],resolution=[4,4],degree=2,levels=3, ...
    finalTime=.02,dt=.002,cfl=[],verbose=0);
g.Tables
```

这些入口固定各自数学问题，不接受通用 `problem` 参数。椭圆／扩散可用 H1 或 LDG；守恒律使用 DG。实际维度、边界、方法和参数范围见函数帮助或工作台的本例说明。空间研究检查时间步减半差异，时间研究固定空间并使用独立细步参考；联合研究只解释指定 h／dt 路径的阶。

`Tables.Accuracy` 保存物理 L1／L2／LInf、比较时刻、网格尺度、时间步和控制差异。LInf 是采样最大值。研究的 `ScientificStatus` 应独立检查，污染控制未通过时不能直接把斜率当作方法阶。不同数值报告可按方法分组，不保证都具有顶层 `Status`。

`transportStudy` 的 `boundary` 和 `dataPreset` 分别选择边界与初值数据。
`meshGrading` 是正标量或逐轴指数：`1` 保持原均匀 Grid，大于 `1` 在下端加密。
非单位分级仅适用于 `meshType="structured"`。周期／入流精度研究逐一划分现有区间，
保留嵌套几何；间断预设执行单次传播基准，输出物理样本和运行报告。
任意指定坐标可直接构造 `mdemat.data.mesh.Grid({x,y,...})`，无需新的网格类型。
SLDG 仍采用守恒弱交叠积分，支持一至三维常速度、周期及凸域时变入流。

镜面反射使用闭合的多速度问题 `reflectionTransportStudy`。壁面交换速度分量，
各方向的误差分别评估后按权重汇总；只有总质量满足反射封闭域的守恒。
`Tables.Velocity` 解释方向编号，`Tables.Diagnostics` 保存总质量、加权L2和实际运行数据。

```matlab
r = reflectionTransportStudy(experiment="space",method="sldg", ...
    meshGrading=1.5,resolution=4,degree=2,levels=3);
r.Tables
b = reflectionTransportStudy(experiment="benchmark",method="uwdg", ...
    meshGrading=1.5,finalTime=1.25,plot=true);
```

本例支持一至三维Grid。`speed`、`phase`、`meshGrading` 接受标量或逐轴向量；
`speed=0` 的轴保持静止。SLDG自动空间研究用单次BE特征转移；迎风DG默认RK4并检查
时间步减半差异。显式步长／方法保留真实取值，科学状态和投影日程敏感性在报告中说明。

## 单次物理问题与输出

```matlab
addpath(fullfile(root,'examples','elliptic'));
r = anisotropicEllipticExample(meshType="unstructured",plot=true);

addpath(fullfile(root,'examples','parabolic'));
r = affineDiffusionExample(meshType="unstructured",plot=true);
r = porousMediumExample(plot=true);

addpath(fullfile(root,'examples','hyperbolic'));
r = burgersExample(shock=true,plot=true);
```

DoC-LDG 的科学示例限于一维周期标量和相应次数；PME 参考支撑须留在计算域中。Burgers 光滑参考限于首次成激波前，激波预设沿用实际方法的限制。结构／非结构选择对应真实网格；广义非结构差分与笛卡尔模板不能视作相同离散。

数值入口返回 `Version`、`Problem`、`Experiment`、`MeshType`、`State`、`Solution`、`Tables`、`Report`、`Manifest`、`Visualization` 和 `Details`。`Details.Options` 记录参数来源与实际公开选项；所有数值规模和扫描都由公开 options 明确决定。默认不绘图、不写文件，显式 `outputDirectory` 才自动输出，`overwrite=true` 才覆盖；`plotTimes` 指定实际支持的显示时间节点。

时间步控制按真实求解器解释：守恒律 CFL 调度将接受态建议步长以 `dt` 封顶，原 `MolScheme` 路径显式 `dt` 优先于 CFL。`degree=p` 是多项式次数；辐射入口 `orders=p+1` 是基函数阶数。等离子体 `resolution` 保留历史 nx 标签，实际区间单元数为其一半；时间扫描使用 `dtList`，不另设被覆盖的基础步长。

```matlab
r = diffusionStudy(experiment="time",outputDirectory="results/diffusion-time");
tables = mdemat.utils.io.readTables(r.Manifest.ManifestFile);
```

`mergePlasmaResults` 是需要已有输入目录的文件后处理。第三方 Ganapol、纯几何／有限元族／算法验证 fixture 不属于应用 GUI 或安装版问题列表。方法派生教程及 `+methodexamples`、`+projectmethods` 位于本目录，讲解实际算法阶段，而非另一套应用入口。

开发者的数学推导、逐入口清单、测试和验收证据保留在源码仓库；安装用户以随包函数帮助、元数据和本目录教程为准。

工作台采用宣纸、丹青和朱红配色及系统中文字体回退。报告按需展开，图/表预览有界，原始结果与导出保持完整。脚本算例的 `plot=true` 仍使用原有独立 MATLAB Figure，与 GUI 实时显示分别控制。
