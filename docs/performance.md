# 性能测量与解释

内测版本固定为 **1.0.0**；复现以源码、输入和环境 SHA 为准。当前验收状态见[计划](plan.md)。
本页保留当前测量、解释边界和历史索引；各次冻结报告中的原始样本、负结果和源码身份不改写。

## 当前 GUI 交互测量

`guiStudyInteractionBenchmark` 在独立 Windows MATLAB R2025b 进程中执行相同字节的
helper、操作顺序、物理参数和 1320 × 900 可见视口；正常服务时钟和 worker 预热保持启用。
父进程八个线程，GUI worker 一个线程。每项保留三次原始样本；profile 独立运行，
仪器化耗时不参与倍率。数学输入逐项核对，测量前不运行测试或 Analyzer。
[开发前](../outputs/checks/pde-gui-study-before-perf-04/gui-study-before-interaction-readable.json)
与[最终采用的实现](../outputs/checks/pde-gui-study-measure-08/gui-study-after-interaction-readable.json)
保留各自源码身份。旧边界命名入口映射为同一方程入口，不改变所测物理配置。
测量后另修正了三个测试合同及四段 beam／plasma 介绍；GUI 算法实现保持不变。
旧测量保留原身份，最终验收分别记录测试源码差异和严格限定的文案资源核验，
不将旧报告改写为修改后的全源码重新计时。

以下为中位数，单位 **ms**。回调时间包含真实 App 及同步校验；稳定时间还包括
`drawnow` 和有界的完整控件几何检查，不是浏览器首次绘制时间。

| 相同交互负载 | 开发前回调 | 当前回调 | 开发前稳定时间 | 当前稳定时间 |
|---|---:|---:|---:|---:|
| Poisson → 线性输运 → 热方程，三次切换循环 | 927.3 | 376.8 | 1221.2 | 616.7 |
| 六个参数分类的切换循环 | 29.2 | 21.9 | 566.9 | 1044.9 |
| 单个真实输入回调 | 36.0 | 23.5 | 153.0 | 138.2 |
| 重复选择同一参数分类 | 1.5 | 1.5 | 112.0 | 128.8 |
| 重复选择同一算例 | 3.3 | 4.7 | 106.1 | 99.1 |
| 手动完整源码探测，内容未变 | 94.2 | 59.6 | 190.2 | 160.9 |
| 强制源码刷新 | 492.2 | 438.6 | 591.5 | 542.1 |

首次实现出现选例回退；独立[选例 profile](../outputs/checks/pde-gui-study-case-profile-07/gui-study-case-profile.json)
定位到每次循环反复创建参数卡片。当前仅复用最多 32 张闲置 UI 卡片，每次启用仍更新
字段描述、验证器、默认值、文件值和来源。源码合同改变和窗口关闭均回收相应资源。

六分类连续切换后的稳定时间、重复选例回调等仍有较慢结果。该循环在六次回调后才
统一等待几何稳定，不能把它解释成六次独立首次绘制。控件复用也有资源代价：相同
热循环中，Figure 内组件由开发前的 260 个变为 491 个，首轮曾为 515 个。
[非计时资源记录](../outputs/checks/pde-gui-study-measure-08/gui-study-cache-resources.json)
中九次导航后创建数稳定为 43，累计复用 71 次，最多闲置 31 张卡片，容量为 32。
这些是 UI 计数，不是进程峰值内存或内存下降证明。

另一次[隐藏容器隔离候选](../outputs/checks/pde-gui-study-measure-09/gui-study-after-interaction-readable.json)
使分类稳定时间回到约 589 ms，却使选例稳定时间增加到约
2027 ms；已撤回该候选，保留完整原始样本。当前保留有界复用的取舍，不追加未验证
的布局框架。后续若继续优化分类切换，应独立测量布局事件和实际浏览器工作量。

`experimentWorkbenchBenchmark` 另测隐藏窗口、完整内容检查和独立结果图，与上表
范围不同。同一非结构 Poisson 结果保留 525 个数值、4200 字节数值载荷，数值与资源
oracle 均不变。三次热调用中位数如下，单位为秒：

| 完整调用范围 | 开发前 | 当前 |
|---|---:|---:|
| 窗口创建及声明的事件处理 | 2.006 | 1.954 |
| 未变内容的完整目录检查 | 0.167 | 0.155 |
| 强制内容检查 | 0.448 | 0.426 |
| 隐藏结果图的创建、重构及 drawnow | 1.508 | 1.490 |

原始范围、首次和热样本见[开发前工作台记录](../outputs/checks/pde-gui-study-before-perf-04/gui-study-before-workspace-readable.json)
及[当前工作台记录](../outputs/checks/pde-gui-study-measure-08/gui-study-after-workspace-readable.json)。
未清空操作系统文件缓存，不称为 OS 冷态；隐藏图窗测量也不代表可见帧率或 PDE 内核加速。
本轮未测分配器或真实进程峰值。已测资源恢复不能外推为整个 MATLAB 无内存开销。
历史原生访问异常、worker 启动超时及一次 asyncio 监听警告仍有未明原因；后续通过
不建立因果修复。当前最终验收进度见[计划](plan.md)。

## 复现与比较规则

```matlab
setupMdeMat
addpath('benchmarks')
interaction = guiStudyInteractionBenchmark(phase="after",outputDirectory=string(tempname));
workspace = experimentWorkbenchBenchmark();
render = benchmarkGuiPlotReuse();
worker = benchmarkGuiWorkerReuse();
```

这些是不同负载；在独立新进程中重现需要首次调用语义的测量。

1. 保持方程、精度、数据类型、稀疏性、网格、输出和实际工作量相同；先核对独立数学 oracle。
2. 分别测准备、完整求解、重复作用、缓存命中、复制、采样和渲染；不能把稀疏 `A*U` 与包含身份验证的公开 matrix-free 调用当作裸核对比。
3. 记录 MATLAB、平台、线程、预热、输入和源码身份、全部重复样本；保留较慢结果，不设通用硬件耗时阈值。
4. 使用 `timeit` 测稳定操作，用独立 `profile` 找实际热点；计时不与覆盖率或其它研究任务竞争资源。
5. 图形比较保持完整计算域、DG 双迹、参考曲线、点数和实际刷新策略。隐藏图窗 no-op、丢帧或降低质量不是同质量提速。
6. worker 总墙钟包含核验、启动、数值计算、编码、IO 和恢复；余量不是纯 IPC 时间。首次引擎启动与常驻进程暖任务分别解释。
7. `whos` 载荷、缓存容量、算法预算、进程采样与 OS 高水位是不同量；高水位增量为零不表示零内存消耗。
8. 保留类型、派生阶段、缓存身份、别名隔离及接受态提交；不能为速度绕过真实方法或以一般回调假定解析线性作用。

## 独立冻结的历史范围

这些记录保留原输入与源码身份，不直接外推为当前代码的收益；不再在 Markdown 重复其数值表。

| 范围 | 原始记录 |
|---|---|
| 上一轮 GUI 交互及工作台 | [独立冻结的验收和原样测量](../outputs/checks/gui-speed-summary.json) |
| 英文工作流及科学时间节点 | [窗口与后处理](../outputs/checks/pde-gui-design-performance-13/gui-design-after-plain.json) |
| GUI 常驻 worker 与一次性启动 | [交替冷／暖任务](../outputs/checks/pde-gui-responsive-performance-07a/gui-startup-after-fresh.json) |
| CLI／GUI 绘图一致性 | [同样式刷新](../outputs/checks/pde-plot-parity-delivery-07/plot-parity-after-render.json) |
| 科学报告及图元更新 | [渲染](../outputs/checks/pde-gui-scientific-delivery-07/gui-scientific-after-render.json)、[报告语义](../outputs/checks/pde-gui-scientific-delivery-07/gui-report-capture.json) |
| PDE 组件准备与复用 | [完整算法负载](../outputs/checks/pde-performance-20/pde-algorithms.json) |
| Grid、stencil 与可选原生核 | [时间／内存汇总](../outputs/checks/accel-performance.json) |
| 屏内 Figure 定位 | [定位验收](../outputs/checks/perf-window-summary.json)，未重新计时 |
| 数值核、装配与显示坐标 | [内核／装配](../outputs/checks/perf-performance.json)、[坐标](../outputs/checks/perf-affine-after/sampling.json)、[完整模拟](../outputs/checks/perf-affine-after/simulation.json) |
| PDE 研究的计时范围 | [构网至物理误差采样](../outputs/checks/pde-ui-performance-21/benchmark-gate.json) |
| 算例标准化及公开 FDM 作用 | [串行样本](../outputs/checks/pde-std-performance-23/standardization-performance.json) |
| 非均匀 Grid 的 SLDG 装配 | [轴交叠与凸交叠](../outputs/checks/pde-sldg-final-04/sldg-cartesian-benchmark.json) |
| 镜面反射长步装配 | [相同反射位移](../outputs/checks/pde-specular-integration-02/specular-benchmark.json) |
| 原生 GUI 的分项比较 | [独立图窗／实时复用／worker](../outputs/checks/gui-performance-summary.json) |
| 单一 options 输入 | [同输入工作台比较](../outputs/checks/unified-options-performance.json) |

其中科学摘要改为精简物理结果后，报告语义与旧完整数据转储不同；其耗时不能当成同义内容加速。
独立图窗创建、几何采样和既有图元刷新也分别解释，不用人为重建图窗夸大原算法收益。

## 保留的数值与性能边界

SLDG 使用保守弱交叠。非均匀矩形张量积分与反射坐标的 `2L` 折叠不等于出发点插值；
首次入流与派生 tabulation 阶段仍有各自合同。没有完整操作收益的 AABB 索引原型已撤回，
[原始负结果](../outputs/checks/perf-accel-after-02/transport.json)和[撤回身份](../outputs/checks/accel-rejected-aabb.json)保留。

稀疏有限性检查以 `nonzeros` 避免为隐式零生成整幅逻辑矩阵，保持相同拒绝条件。
未完成的原压力运行不能进入加速比；[原生探针](../outputs/checks/pde-gui-design-final-12/gui-design-sparse-validation-probe.json)
仅测所声明的临时数组存储。旧辐射基线存在轴布局错误，只作两处非共轭转置适配后才与优化实现计时；
[修正版基线](../outputs/checks/perf-corrected-baseline.json)保留独立身份，错误旧结果不作正确算法的对照。

原生 stencil 的支持范围、编译与回退见[原生核指南](native-acceleration.md)。微小任务的 native
调用开销、portable 路径较高的内存样本以及其它回退结果都保留在历史数据中。
[OS 高水位样本](../outputs/checks/perf-accel-memory-stencil_native-v2/memory.json)不是算法独占峰值。

后续优化先输入实际大规模方程的 profile、工作集与科学输出要求；确认准备或重复作用的完整收益后，
再利用实际方法对象的缓存生命周期。具体保留／拒绝／待测路径见[性能审查](performance-audit.md)，
数学方法及观察合同见[数学说明](mathematics/README.md)和[GUI 运行设计](design/gui-runtime.md)。
