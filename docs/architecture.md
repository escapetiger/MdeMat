# 六层对象架构

完整算法保留方法族及具体算法对象；派生类覆写真实数学步骤，接受态、缓存一致性与最终提交由owner保护。独立QR、权重、交点、递推等明确运算保留函数，不建立全项目总Solver或StageContext。

| 层 | 实际职责 | 公共组件 |
|---|---|---|
| utils | 无数学对象语义的通用工具 | Config、Timer、进度与图形资源、IO；简单数组工具函数 |
| data | 数学表示与不变量 | Function、Geometry、Mesh/Graph、索引布局、MatrixFactors 与数值记录 |
| internal | 受控的实现与记录机制 | 固定身份/数值协议，不建立算法服务中心 |
| common | 通用算法、空间和运行组件 | 普通ODE、残差DAE、structured族与分裂；具体线性/非线性/低秩方法、求积/插值/谱、几何定位、Study；FEM/FDM 的真实数学阶段；曲边/hp 不在当前支持范围 |
| custom | 专用离散结构与耦合 | DG/SLDG 装配、转移、动理学表示；State/Scheme 的实际方法工作态 |
| application | 完整问题与求解器 | LDG/PDG、连续/非连续变分、Heat、完整 FD 及动理学求解器，组合实际下层方法对象 |

```mermaid
flowchart TD
    A[application] --> C[custom]
    A --> M[common]
    C --> M
    M --> D[data]
    D --> U[utils]
    M --> U
    C --> D
    C --> U
    A --> D
    A --> U
    M -.受控实现.-> I[internal]
    C -.数值记录.-> I
    I --> D
    I --> U
```

演化对象持有接受解、时间、方法历史及缓存；运行内核安排观察/停止/输出，不建立另一个可独立修改的公开时钟。应用读出积分器结果。数值解数组与显式 snapshot 为值；结果中的 State/Space 按声明的共享身份合同使用，持久化须由实际 owner codec 处理。State.History.time 是诊断的采样标签，不是第二套推进时钟；State.AcceptedTime 从绑定的方法对象只读取得。这是 live view：保留该 State 也会保留绑定 owner 及其缓存；需要独立数值记录时使用项目 snapshot/codec，或显式解绑 TimeSource。该合同不扩展到任意 MATLAB builtin save(obj)。

ODE 的方程是 M(t)u'=f；积质量通过 q=Mu 变换；残差 DAE 是 R(t,y,ydot)=0；SL 的二时转移由相应 owner 明确声明。统一对象使用方式不能混淆这些方程。

普通ODE在common.ode，残差DAE在common.dae，乘积质量/增广/SL历史族在common.dae.structured。已有Lie/Strang在common.splitting中组织真实因子；common.execution只安排运行、时钟数值、观察与资源，不作为选择方法的中心。数值记录按方程形式、算法身份及 schema 恢复，不因算法简称相同而混淆不同方程。

数据层已有对象的不变量、共享和数值记录合同保留；不为数量统一将所有handle改值类。几何查询、符号一次性操作、QR与差分权等明确的数学内核可直接使用函数。

源 API、数值记录和科学适用范围分别验证。曲边、hp 自适应及其他未支持问题需要独立数学设计与测试；现有接口不隐含其正确性结论。

## 实际对象与扩展边界

下表说明实际实现的所有权与调用路径。

| 对象族 | 基类保护的内容 | 专用类实际覆写的阶段 |
|---|---|---|
| `common.ode.OdeIntegrator` / `common.dae.DaeIntegrator` | 接受解/时间/历史及完整候选诊断的验证与提交 | 具体方法的 `step`、`stage`、线性/非线性阶段；不能在校验完成前发布接受态 |
| `common.dae.structured.ConstrainedIntegrator` | sealed `step` 的操作锁和失败恢复、protected 数值工作态及受控 codec | 各方法自然签名的 `computeStep`、`stage`、`setLhs`、`setRhs`；一般 tableau 仍可显式配置 |
| `custom.execution.Scheme` / `OdeScheme` | 构造收尾、冻结配置、模型身份、实际 TDisc 的兼容绑定 | 叶子构造最后 `completeConstruction`；`setup`、`configure`、资源绑定及模型字段分类 |
| `custom.dg.AdjointAssembly` / `WeightedAdjointAssembly` | 普通算子对的固定公共合同与单次装配保护 | 普通与加权分别命名的体/面数学阶段；额外必需 weight 不覆盖父接口 |
| `custom.dg.EllipticAssembly` | 组合实际 Pair；验证消元结果和借入 pair 的配置身份 | `assembleOperatorPair`、`condensePair`、`assembleBoundaryPair`、`condenseBoundaryPair` |
| 变分和 Heat 完整方法 | 空间矩阵缓存、最终恢复场校验和提交 | `spatialParameters`、实际 form/assemble/recover 阶段；参数变更必须显式参与缓存身份 |
| `common.fem.Element` 与 `element` 中的具体元 | 表示、物理对偶、求积视图、系数分解和几何变换缓存 | `referenceCandidates`、`candidateMap`、`dualSystem`、`constructTransform` 等；`tabulateCell`、插值和装配调用同一实际元 |
| `common.fem.BilinearForm` 与 Mass/Stiffness/Hessian/Divergence/CurlCurl/BoundaryMass | 求积与选择、局部形状校验、全局散布和作用方向 | `localMatrix`、`tabulatePair`、`integratePair` 等；稀疏装配与 Matrix-free 作用共用实际局部阶段 |
| `common.fdm.FiniteDifferenceOperator` 与 Derivative/Laplacian | 网格快照、完整 stencil 计划、配置身份及矩阵缓存 | `buildAxisStencil`、`applyTerm`、`assembleTerm`、`liftTerm`；显式、转置/伴随和边界 lift 保持同一离散定义 |
| `common.fdm.GeneralizedLaplacianOperator` | 非结构节点、周期商映射、认证多项式模板与矩阵缓存 | `buildPlan`、`assembleLaplacian`、`applyLaplacian`；总次多项式权重不冒充张量积差分 |
| `utils.analyze.ProgressMonitor` 与 `custom.execution.RunProgressMonitor` | 观察计数、阶段耗时、重入保护和终止报告 | `readClock`、`sampleMemory`、`writeProgress`、`decorateReport`；它们观察接受点，不拥有数值解或推进时钟 |

构造便利函数只产生实际对象；具体算法不先降为方法标签再交给另一套循环。完整应用组合这些组件，数学方程、离散方法和物理预处理仍由相应所有者表达，见[应用方法](design/application-methods.md)与[可执行阶段示例](../toolbox/doc/ProjectMethodExtensions.m)。

本地失败回滚与文件恢复采用不同接口。时间方法及线性方法的 `captureWorkspace` / `restoreWorkspace` 绑定同一实际 `Owner`，保存明确声明的数值缓存；它们允许合法的未使用历史槽，不调用文件 codec。文件 checkpoint 仍验证已接受边界、已使用历史和模型/空间身份，不包含运行时帧、借入句柄或缓存分解。`MolScheme` 在副本上调用应用的 `prepareCheckpointState`，补齐由已验证配置定义的布局，再进行严格恢复；不会重放初值或推进时间。边界与派生合同见[时间运行工作帧](design/temporal-runtime-workspaces.md)、[有限元对象](design/fem-method-objects.md)和[进度对象](design/progress-monitor.md)。

## 配置、模型身份和迁移

`Scheme` 的基构造器不调用未完成的叶子初始化。每个具体构造器在自己的参数就绪后调用
`completeConstruction('qualified.ClassName')`，再执行 setup/configure/资源绑定；已有外部子类也须增加这一行。
缺少收尾时公开使用给出 `ConstructionIncomplete`，不能依赖第一次读取 Config 隐式初始化。

`modelConfigurationKeys()` 由实际模型所有者的 `nonModelConfigurationKeys()` 筛选，
`modelIdentity()` 只序列化这些数学字段。基础 serializer 不按 analysis/components 等名称猜测物理含义；
历史格式一的固定字段语法仅留在兼容读取边界。观察配置与物理配置可以同名，但角色必须由 owner 明确。

当前网格与实时显示接口及数学定义分别见[网格指南](mesh-and-rendering.md)、[应用方法](design/application-methods.md)、
[时间积分](mathematics/time-integration.md)、[DG 形式](mathematics/elliptic.md)。普通 ODE、DAE、structured 和
分裂的方法族保留；候选型分裂无接受时钟时明确拒绝读取接受态，不创建伪时间。

## 一般 PDE 与专用离散组件

`custom.dg.NumericalFlux/RusanovFlux` 表达真实法向数值通量，
`ConservationLawAssembly` 负责非线性体/面残差及局部质量求解，canonical 面只算一次并反号散射。
点状态为 `m×nq`，系数仍为标量基的 `ng×m` 字段列；应用在投影边界显式转换，不能混为向量元的内在分量。
`application.hyperbolic.ConservationLawSolver` 组合实际通量、装配和普通 ODE，
动态 CFL 在每个接受态重算，仍复用 `common.execution` 的受控调度与实际积分器时钟。

`custom.dg.LdgEllipticAssembly` 先构造不加权弱梯度，再施加物理张量质量，
供 `LdgEllipticSolver` 和 `LdgReactionDiffusionSolver` 复用。
新 `ConformingEllipticSolver/NonconformingEllipticSolver` 复用增强的 Primal 真实阶段；
保留父族原名与外部继承合同，避免仅为改名重建第二套矩阵、约束和提交机制。
通用漂移双线性形式属于 `common.fem.ConvectionForm`；具体 PDE、D/N/R 分区与正定系数策略属于 application。

非线性势函数的 `DoublyConservativeLdgAssembly` 是不同的数学格式，不能作为一般 LDG 的名字别名：
它离散 \(q=A(u)_x\) 及稳定修正通量，并满足连续 P1 帽函数对偶矩恒等式。
当前一维周期、p>=1、非均匀及重排网格合同明确；二维 DoC 需要分量选迹的专项设计。
`DoublyConservativeDiffusionSolver` 仅在最终接受态重构公开辅助场，试算 q 不属于时间接受态。

新 `ellipticProblem`、`reactionDiffusionProblem`、`conservationLawProblem`、`potentialDiffusionProblem`
各自具有封闭字段及明确方程，不扩张旧 Poisson/advection/diffusion 记录的语法。
固定 K、rho、c、Robin 系数的 owner 生命周期内复用空间矩阵；改变回调捕获的外部数据后必须 reset。
新时间载荷捕获实际装配及普通数学数据，避免与 owner 的引用环；多字段直接共享矩阵列，不扩成字段 Kronecker 系统。

公式与接口详见[一般椭圆](mathematics/general-elliptic.md)、[容量扩散](mathematics/general-diffusion.md)、
[守恒律](mathematics/conservation-laws.md)、[双重守恒 LDG](mathematics/doubly-conservative-diffusion.md)。

镜面输运用独立的 `specularTransportProblem` 表达闭合离散速度族，复用原来的两个具体输运求解器。
`common.geometry.reflectionPartners` 只处理速度对合；`custom.sldg` 和 `custom.dg` 分别负责
镜像弱转移和壁面未知量耦合。应用负责物理初值投影、稠密 `ng×nv` 工作态及速度身份绑定的 checkpoint，
空间算子保持稀疏。该模型需要速度之间的真实耦合，不适用上段独立字段共享矩阵的简化。
范围、布局和数学阶段见[镜面反射设计](design/specular-transport.md)。

## 用户研究接口

`toolbox/examples` 是六层库之外的用户问题与实验入口，按 ODE、椭圆、双曲、抛物、等离子体和辐射输运组织，不新增第七个数值算法包。纯几何、有限元族和方法验证属于源码测试 fixture；阶段派生教程及其 `+methodexamples`、`+projectmethods` 位于 doc；第三方 Ganapol 参考位于 `third_party/ganapol`，均不混入应用 GUI。计算主体位于 examples，文档说明方程与调用；examples 不从 doc 加载实现。共享制造解及单次PDE研究回调位于 examples 的 `+mdematstudy`，不进入生产求解器的数据合同。

`ellipticStudy`、`diffusionStudy` 和 `manufacturedBurgersStudy` 分别固定数学问题，按适用范围选择空间、时间、联合、边界或性能实验，内部共享包内实现 `mdematstudy.pdeStudy`；通用 `common.execution.accuracyStudy` 复用现有 `Study` 运行显式案例，不解释 Mesh、State 或物理分量。应用提供实际求解与物理误差，观察/输出只读取结果。研究状态、隔离误差检查及数学收敛是不同结论，见[研究入口](examples.md)。旧 structured/SL/动理学研究保留实际协议，不因入口相似而删除其方法族。

普通值身份检查统一为 `utils.base.isPlainValue`；它只拒绝函数、对象和资源，不承担有限性或系数正定性校验。缓存身份与可移植模型身份仍由各自所有者构造，不能用一个普通值谓词代替数学身份。

## GUI 实验入口与接受态显示

`mdemat.experiments()` 创建原生 `application.experiment.ExperimentApp`，无需 Python、浏览器或 PCT。窗口拥有一个合并服务 timer 和延迟创建的 `WorkerSession`；每次 `ExperimentRun` 借用这个专用 MATLAB，实验结束后复用进程，窗口关闭后合作退出。原同步调用和一次性隔离 worker 保留各自语义。

原生调用路径是 `ExperimentApp → ExperimentRun.queue → WorkerSession → serveWorker → runWorker → 原 example → application/custom/common`。MAT 二进制记录传输命令、小进度和终态；不把 timer 称为并行线程，也不把数值循环放进 GUI 事件处理器。每个任务恢复工作目录、路径、RNG 和线程设置；只管理本窗口拥有的进程和临时目录。停止与关闭在原数值 owner 的安全边界生效，保留真实部分结果，不强杀分解内核。

数学目录与帮助来自 `resources/experiments.json`，输入合同来自安全解析的 `arguments`，相邻 `<entry>.options.json` 提供唯一默认值。未编辑默认值跟随保存的源码，显式用户值保留；运行前强制核对内容身份。普通受信入口只局部卸载对应函数；共享/私有/类/基资源/原生变化要求新会话，不能对主会话执行全局 clear。运行中源码改变请求安全停止，不把旧解伪装成新代码输出。

`common.execution.RunControl` 观察实际接受边界，不持有第二套时钟。原始接受值可以随后转换为物理场；`replaceSnapshot` 的 `sampled` 通知只报告已接受物理表示，不能再计一次接受步。完整、部分、尚无成果取消、数值失败分别呈现；Snapshot、Time、Boundary 对应真实成果，准备下一案例不覆盖上一个接受身份。

计算子进程不创建实时 Figure。`resultViewData` 按需抽取用户选择的真实物理解，`resultFrame` 生成有界 plain 帧，完整几何内容决定 GeometryId。选择命令与帧绑定源码身份和递增选择序号，旧变量帧不得覆盖新选择。相同几何只传一次，后续 MAT 帧更新值和时间。实时与运行后绘图使用同一个 `ResultPlot`，复用 axes、网格线、场和 colorbar；关闭实时图不自动弹回。静态网格与场值各自失效，DG 单元迹和缺失值不被强制连接。

界面只在变化时写控件，表预览、结果目录和报告树按需生成。默认科学输出由 `scientificTables/scientificReport` 保留误差、物理诊断与实际耗时／内存，完整数值记录为显式高级导出。历史结果绑定它自己的科学摘要，不混入新失败的时刻和身份。实时显示预算不改变系数、求解网格、误差容差或完整导出。终态结果按既有固定 codec 单次传输、恢复，但不是积分器 checkpoint。内存是采样值，不能将最大采样称为真实进程峰值。

当前 GUI 生命周期、缓存、关闭恢复与测量规则见 [GUI 设计](design/gui-runtime.md)，操作见 [用户指南](experiments.md)。实时和运行后图形读取相同物理视图；原始数据导出与默认科学摘要分别选择。

## 算例与 GUI 的参数边界

算例的公开输入只有一套 `options`。入口的 native `arguments` 定义类型、形状与
验证器，相邻 `<entry>.options.json` 是默认数据的唯一来源。解析顺序为默认值、
可选 `configFile`、显式具名参数；随后由算例根据物理关系生成内部 Config。
内部 Config 继续维护求解器自身的不变量，不再作为第二套公开实验输入。

GUI 的分类、帮助和有限规模样例属于元数据，不复制数值默认值。GUI 与命令行使用
相同解析和匹配检查，保留显式空值与显式默认值的所有权。默认数据更新可在空闲时
热刷新；真实代码、私有实现和类的变动继续遵守运行身份及新会话合同。排队与调用
核对已审阅的配置身份，调用开始后冻结个人文件参数，避免运行中混用两份配置。
数值结果记录有效选项及其来源，不改变接受态、历史或 checkpoint 的格式。


### 方程、维数与实验类型

应用算例按方程组织，空间维数通过显式能力元数据筛选；ODE 无空间维数。
边界类型、初值与源项属于同方程的数据，模拟、空间／时间／联合精度、边界验证、
参考比较和计时各有实际研究流程。导航只向支持维数的真实入口传递其声明的选项，
不建立另一套数值运行框架。不同离散方法继续由具体求解器对象执行。

边界命名的 Poisson、标量输运和热方程研究合并为各自的问题入口，原数学数据保留为
具名 preset，实际物理区间使用 `domainBounds`。旧域尺度迁移按原配方解释半宽／全宽，
不根据新边界名猜测。镜面反射的速度间耦合不能替换为单速度标量输运。

`application.experiment.observationPlan` 是小型纯值运算：从 T、`plotTimes` 或
`plotInterval` 得出有界观察节点。GUI、命令行观察与 worker 捕获共用此结果，
不拥有接受态或改变求解时钟。界面展示有效 `[0,T]`，互斥模式通过一次原子编辑切换。

### 当前工作台参数与观察职责

`application.experiment.OptionEditor` 仅维护 UI 控件、显式编辑和未完成草稿。
有限取值通过 dropdown/listbox 输入，普通逻辑值使用 checkbox；独立数学算法
继续保留原方法族。控件不持有第二份数值状态，不注册计时器，不读取配置文件。
唯一显式参数记录由编辑器拥有，重置删除覆盖键；文件和源码默认值仍由既有
`resolveOptions` 解析，GUI 不加入快速模式、Use 开关或隐式数值预设。

`options.plotTimes` 是命令行与工作台共有的观察计划。支持线性采样观察的
数值所有者明确声明合同；结果帧分别记录 requested/observed/accepted support
时间和区间，不能把插值帧当成已接受系数或 checkpoint。不支持插值的所有者
仍保留真实接受端点并准确标注。prepared 初值只在同步观察边界借用，不增加
接受步，不更新最终接受成果身份。GUI 的 FPS 仅控制展示节奏；请求帧按序保存、
展示和回放，连续预览才合并中间显示。设置与结果占据独立全宽页面；只有一个
服务计时器，参数行、求解子进程和绘图 artists 分别复用。
