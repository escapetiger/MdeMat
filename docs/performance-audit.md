# 已验收的算法与原生核审查

本文保留此前已验收的算法/原生核专项，版本为 **1.0.0**；下文“本轮”均指该专项及其冻结源码，不能替代当前问题工作台的验收；当前进展只见[计划](plan.md)与[验收汇总](../outputs/checks/live-workbench-summary.json)。该审查以当时的工作区为基线，覆盖六层生产代码、所有实际 common 模块、测试、基准、checkpoint、构建和发布。静态模式用于发现候选，真实调用路径、数学 oracle 和同机配对计时用于决定是否保留优化。类、循环、`full`、`kron` 或 `repmat` 的存在本身不说明性能低。

逐文件源码身份及理由分别保存在 [common 审查](../outputs/checks/accel-final-common-audit.json)、[data/utils 审查](../outputs/checks/accel-final-data-audit.json)和 [application/custom/internal 审查](../outputs/checks/accel-final-application-audit.json)。这些记录区分全目录静态扫描与重点实现人工复核，不声称每一行都经过动态 profiling。早期快照包含随后撤回的候选，最终交付身份还需与收尾门禁的源码核对结果一致。

本页区分以下状态：

- **已实施**：当前保留的代码调整，速度结论只限对应完整测量负载。
- **保留**：实现具有必要的数学、扩展或所有权合同，本轮没有依据替换。
- **拒绝**：违反合同，或实测没有足够收益，不保留相应复杂度。
- **待测**：静态机制或分配规模值得研究，尚不能称为瓶颈。
- **收尾核对**：末轮发现的边界问题正在独立修复，必须绑定最终源码重新验证。

详细计时、内存解释及原始数据索引见[性能说明](performance.md)，该专项验收见[冻结汇总](../outputs/checks/accel-summary.json)。图窗、显示采样及数值内核的结果保留各自源码身份，不重复计为当前 PDE 扩展收益。

## 当前保留的改动

| 具体路径 | 调整与收益来源 | 数学及扩展边界 |
|---|---|---|
| `data/mesh/Grid.m` | 对可证明浮点可分辨的原生 affine 轴，避免工厂构造时生成完整轴节点和常间距向量；尺度使用已声明间距 | 充分条件不成立、近 ULP、特殊存储、显式非均匀或派生输入保留原验证；实际 Indexer、F 顺序及公共几何公式保持 |
| `common/fem/scatterMatrix.m`、`scatterVector.m`、`private/scatterSparse.m` | 行列 ID 与值分列，避免复数三列 COO 再拆列；索引保持精确 double，不随 single 值舍入 | 重复项仍由 sparse 合并；矩形块、缺失邻居零 ID、复数、选定自由度及原错误标识保持；没有重写有限元方法族 |
| `common/linalg/DirectSolver.m` | 范数随该 owner 的分解缓存；单 RHS 保持直接路径；全稠密多 RHS 在预算内批量计算残差 | 真残差、归一化和逐列接受判据保持；稀疏输入及精确零容差保留原逐列作用；因子与范数共同失效，派生阶段仍执行 |
| `common/geometry/PointLocator.m` | 原查询和映射后检查记录顺序；有序时省去全局 sort 和整套重排，计数使用标量填充 | 闭单元归属、CSR 顺序、参考坐标列、outside 和预算保持；无序派生候选回退原排序，不跳过 candidate/map 阶段 |
| `custom/dg/AdjointAssembly.m:assembleConstantBoundaryFluxVector` | 已知原生 Element 每面读取一次现有 `fluxData`；方向无关的面矩在本次调用内只恢复一次 | 精确类型白名单之外保留原 getter 和每个方向的 `solveMoments`；系数、法向、惩罚、散射及边界回调保持 |
| `application/radiation/MacroMicroState.m:lazyTraceEvaluate` | 同一原生类型白名单使用现有只读面节点，避免为取 Nodes 克隆整组可变 Integrator | 派生元保留真实 getter；宏/微投影、入流/候选出流、工作态复制和回调次序不变 |
| `common/fdm/applyStencil.m`、`private/fdmStencilEntries.m`、`private/stencilApplyMex.c` | 提供可选均匀/CSR stencil C 遍历；原始局部记录直接作用，减少展开索引及临时工作数组；小任务保留 MATLAB | normal、非共轭 transpose、adjoint、多 RHS、矩形 ghost、重复目标和复数合同保持；每次验证公开可变记录；不持有 State、回调或跨调用缓存 |

`DirectSolver` 首个候选在稀疏/冷求解上出现回退，已据原始测量恢复稀疏局部性并保留直接单列路径，不能只展示较快的稠密负载。FDM 显式 native 在小负载上较慢，自动分派因此设置保守规模门槛。两类负结果均保留。

### 完整操作的配对证据

装配、直接求解和辐射源配对为 `outputs/checks/perf-accel-before-03/` 与 `perf-accel-after-02/`，各保留三次 `timeit` 估计。末轮定位及 stencil 以 `perf-accel-final-validation-01/` 为准：定位为三次完整调用 wall 样本，stencil 为三次轮换后端的 timeit 估计。相同 helper、输入、精度和独立 oracle 保持；profile 单独运行，不用仪器化时间计算倍率。

| 相同完整操作 | 已测结果及限制 |
|---|---|
| 复数 DG 稀疏矩阵／载荷散射 | 约 1.70×／1.97×，包含公共装配验证及 sparse 合并 |
| 绑定稠密算子重复 RHS／稠密多 RHS | 约 3.46×／1.95×；稀疏复数多 RHS 约 1.02×，没有统一大幅加速 |
| DG 二维／三维完整边界作用 | 约 4.71×／3.70×，独立复数多场 oracle 保持原误差 |
| 实际辐射 `S(candidate,t)`，四／十六微观模式 | 约 1.84×／1.53×，候选及完整源输出逐值相同，owner 不变；不外推为完整时间积分或 PDE 倍率 |
| Grid 内部点／共享顶点定位 | 最终源码完整查询约 0.96×／0.98×；重合单纯形压力负载约 1.07×，不能称所有几何查询加速 |
| 65536 行 stencil | 最终 native 作用约 2.00–3.59×，自动模式约 2.00–3.44×；1024 行显式 native 更慢，自动模式走 MATLAB |

新进程内存记录位于 `perf-accel-memory-*/memory.json`，报告 OS 工作集高水位、操作前后进程内存及源码身份。运行时、输入与预热共同影响高水位，不能解释为算法独占分配器峰值。最终 portable 生命周期修复后的内存与 native 结果分别以 `stencil_matlab-v2`、`stencil_native-v2` 为准；旧 portable 较高样本仍保留，完整数据见[本轮汇总](../outputs/checks/accel-performance.json)。

## common 全部实际模块

实际模块为下表所列的十四个。不存在的旧 `approx`、`quadrature`、`interpolation`、`nonlinear`、`spectral` 包不作为新空模块重建。

| 模块及代表路径 | 结论 | 保留的合同与下一步证据 |
|---|---|---|
| `ode/OdeIntegrator.m`、`ExrkIntegrator.m`、`DirkIntegrator.m`、`ImexrkIntegrator.m`、`BdfIntegrator.m` | 保留 | 具体方法真实阶段、接受时钟、启动/历史、拒绝和回滚；局部分解由方法 owner 管理，不缓存一般 RHS |
| `dae/DaeIntegrator.m`、`DirkIntegrator.m`、`BdfIntegrator.m` | 保留 | 残差 `F(t,y,ydot)=0`、约束一致性和阶段历史独立于 ODE；没有测到应迁入 C 的无状态热点 |
| `splitting/SeparableIntegrator.m`、`LieTrotterIntegrator.m`、`StrangIntegrator.m` | 保留 | 因子次序、有符号子步和实际 flow 阶段；不同子流不共享可变执行缓存 |
| `execution/solve.m`、`evolve.m`、`Study.m`、`private/resourceCleanup.m` | 保留 | prepare/advance/accept/observe/finalize、资源租约及异常清理；接受时钟权威，不为少调用而删科学输出 |
| `linalg/DirectSolver.m`、`KrylovSolver.m`、`FlexibleGmresSolver.m` | DirectSolver 已实施，其余保留 | 原生分解、真实残差和预分配 Krylov；不建立统一 Operator 或共享分解管理器；加权 QR 复用须明确 metric owner |
| `optimize/FixedPointSolver.m`、`NewtonSolver.m`、`NewtonKrylovSolver.m`、`PreconditionedNewtonKrylovSolver.m` | 保留 | `G(x)-x` 与 `F(x)`、步长与残差分开；J/Jv、缩放、forcing、线搜索、外/内层及预条件残差保持；Krylov 复用 linalg |
| `integrate/OrthotopeRule.m`、`MonteCarloOrthotopeRule.m`、Gaussian 规则族 | 保留；张量积构造待测 | 物理测度、概率归一化、面退化、节点/RNG 顺序；逐轴填输出可能少建 ndgrid，须测实际生成阶段和峰值 |
| `interpolate/BarycentricInterpolator.m`、`barycentricWeights.m`、`private/barycentricRows.m` | 保留；多遍行核待测 | 二型 Lagrange、精确节点再现、距离缩放及补偿分母；复杂样本轴和真实 `interpolationRows` 扩展阶段保持 |
| `spm/SpectralSpace.m`、`HermiteProjection.m`、`derivativeMatrix.m`、`ModalFilter.m` | 保留 | 模态顺序、Fourier 相位、正交归一化和复系数方向；Hermite 融合权重不能展开成不可表示的独立数组 |
| `lowrank/applySeparated.m`、`compress.m`、`KslIntegrator.m` | 保留；多项块核待测 | 因子内作用、共轭右作用、range-balanced 运算及截断证书；少量稠密块的 CSC 可能更贵，不凭名称改存储 |
| `geometry/PointLocator.m`、`GridPointLocator.m`、`SimplexPointLocator.m` | 末端组装已实施；极小尺度收尾核对 | 原候选/映射阶段与多重归属保持；subnormal 轴逆映射独立修复，不归为排序优化的速度收益 |
| `symbolic/compileFunction.m`、`OrthogonalPolynomialBasis.m`、`saveFunction.m`、`loadFunction.m` | 保留 | 符号推导与 data.function 数值表示分开；隔离可选 Symbolic Math Toolbox，C 包装不能消除符号引擎成本 |
| `fdm/applyStencil.m`、`stencilMatrix.m`、局部 stencil 和边界组件 | 可选原生核已实施 | 显式/Matrix-free 并存，时间推进及求解复用 ODE/linalg/optimize；公开记录、极端范围及 MATLAB 回退保持 |
| `fem/scatterMatrix.m`、`scatterVector.m`、`polynomialTabulation.m`、`referenceValues.m` | 散射已实施；元族保留 | 物理 dual、定向、Piola、约束及 CG/DG、H(div)/H(curl) 不变；值/梯度/Hessian C 核只是候选，缓存命中和冷构造分开测 |

## 六层边界及完整覆盖

| 层／模块 | 当前决定及具体边界 |
|---|---|
| `utils.array` | `khatrirao.m` 已有稠密广播；kronecker、fold/unfold 保留 sparse/integer/logical 语义。请求输出所需数组不算冗余，不加 C 转发包装 |
| `utils.analyze` | `weightedError.m` 已有普通安全路径和极端回退；ProgressMonitor、memorySnapshot 保留限频和接受态语义，不把采样称为分配器峰值 |
| `utils.base`、`utils.environment`、`utils.io` | 保留 Config 值语义、scoped 环境、精确 shape/class/sparse codec 与预算；大记录增量 hash 仅待测，不改字节及 NaN/有符号零身份 |
| `utils.visual` | 保留持久图元、独立 Figure、屏内 OuterPosition 及手动/借入窗口所有权；本轮没有新的同质量渲染提速结论。重复验证候选另列待测 |
| `data.function` | 保留数学函数/基表示、稳定 log/hypot、Hermite recurrence 和精确相位；CardinalKernelBasis 工作集及 CompiledFunction 准备列待测，不加统一函数执行框架 |
| `data.geometry`、`data.mesh` | 几何不变量、lazy affine 与实际 Mesh 保留；Grid 构造/尺度已实施；cellTopology 已有预算及不可变缓存，优化须保留 canonical ID、取向及持久化身份 |
| `data.index`、`data.sample` | MultiIndexer 的整数容量、F/C 顺序、展开预算保持；field/quadrature plain record 可变，外部消费完整验证，不加永久 trusted 标志 |
| `data.lowrank` | MatrixFactors 显式 materialize、因子采样及已验证 metric 复用保持；HT/TT 使用 plain record 和显式可选激活，不隐藏稠密展开 |
| `internal.checkpoint`、`internal.restoreCoefficientDefinition` | 保留显式 schema、模型/回调身份和历史归一化；不是热循环公共算法收容层；工作态快照不经文件 codec |
| `common` | 上表覆盖十四个实际模块；不下沉具体 State、Scheme 或完整求解器，也不让公共算法依赖 custom/application |
| `custom.execution.State`、`SpatialState`、`KineticState`、`custom.execution` | 保留数值工作态、Scheme/MolScheme owner、缓存、提交及异常回滚；COW 快照不等于已发生整数组复制，不能据推测删除 |
| `custom.dg`、`custom.kinetic`、`custom.sldg` | 保留体/面装配、角矩、专用空间和守恒转移；只读面数据复用不绕过派生阶段；SLDG 索引已撤回 |
| `application.elliptic`、`hyperbolic`、`parabolic` | 具体求解器、结构/非结构选择及算子/分解 owner 保持；同方程、空间、容差、步数和终点才可比较完整求解 |
| `application.plasma`、`radiation`、`electromagnetic` 及问题构造 | 保留实际投影、物理边界与专用隐式阶段；辐射候选出流依赖 trial state，不能当纯时间源；Hermite 阶段使用明确仿射合同 |
| `tests`、`benchmarks`、`buildUtilities`、CI/发布 | 保留数学测试和生命周期验证；基准绑定源码及完整操作；只剪去被取代开发记录，不删慢回归或放宽容差制造通过 |

### 保留辐射投影工作态隔离

`MacroMicroState.projectionWorkspace` 保留实际类的 `copy`，由 `copyElement` 分离可变角空间权重、清理瞬时采样缓存；重入 guard 和 `onCleanup` 保持。接受 DOFs、系数、历史及 owner 缓存不能被边界回调或异常中的临时投影污染。

实际单次 `S` profile 中，八次 projectionWorkspace 仅约 7.6 ms，仪器化整体约 512 ms。较明确的重复工作来自 `Element.get.Flux` 克隆整组 Integrator，因此只改两个已测消费者。前后同一有界源 profile 的 Flux getter 从 42 次到 2 次，Integrator.copy 从 221 次到 61 次，边界回调仍为 16 次，owner 不变。仪器化时间不用于提速倍率，完整源 `timeit` 另见前表。

不将有副作用的物理回调、Jv 或任意派生投影按输入身份缓存，也不复用 owner 作临时工作区。类数或 copy 调用数减少本身不是目标。

## 历史性能专项中已拒绝的候选

**SLDG AABB 索引已撤回。** 三个完整公共装配确实进入候选索引，独立交叠 oracle 也通过，但一维 129 单元从 0.41173 s 到 0.41392 s，4096 单元从 15.594 s 到 15.658 s，二维 130 单元从 1.00496 s 到 1.00388 s，基本持平。profile 显示实际 physicalValues、几何及基函数阶段占主要成本，不能把局部筛选减少算成整体提速。

当时的 `custom/sldg/private/polytopeTransfer.m` 已逐字节恢复专项开始时的源码，删除新增 buildAabbIndex.m 和 aabbCandidates.m，不保留无实测收益的排序、索引存储及两份 helper。原始数据及候选 SHA 保留于[撤回记录](../outputs/checks/accel-rejected-aabb.json)；TestSldgOverlapOracles 的一至三维独立交叠测试保留原规模、断言和精度。本轮[非均匀 Grid 设计](design/sldg-nonuniform.md)同时替换矩形交叠积分与搜索，属于独立方案，不能与这次历史撤回混淆。

同时拒绝以下未经证明的捷径：无条件接受近 ULP affine 网格、按路径/mtime 信任可执行资源、为可变采样记录保留跨调用 trusted 标志、对所有尺度使用朴素平方距离、隐藏低秩 materialize、跳过派生真实阶段，以及把科学输出减量计为算法加速。

## 需要测量的后续候选

以下均是静态候选，**尚未确认为运行瓶颈**。新增实现前须有真实消费者、同精度 oracle、同输入完整操作计时和内存范围说明。

| 路径及已知机制 | 最小研究方向 | 必须保留的条件 |
|---|---|---|
| `data/function/CardinalKernelBasis.m:logDistances`：只需每节点一个 LogWeight，但构造 n×n 距离/log 及稳定化工作数组；n=10000 时单个 double 矩阵约 800 MB | 测真实规模后，对中心行分块，避免整套 n² 中间工作区 | 完整逐行求和顺序、重复节点检查、稳定 log-hypot；不能随意分块被求和轴；此处仅为数组大小模型，未测峰值 |
| `utils/visual/Visualizer.m:render` → `private/updateFieldArtists.m` → `selectComponent.m`：帧入口验证后，每个原生 panel 再经公共选择入口验证全数据 | profile 大型真实帧；考虑本次调用已验证数据的私有选择 worker | 每个公共入口/每帧仍验证可变数据；先证明 RenderFn、资源及值隔离，不缓存上帧可信状态 |
| `data/function/CompiledFunction.m`：构造读取元数据并验证/编译全部表达式，包括所需前缀之外条目 | 单独测准备；优先 owner 复用，再研究有界纯语法复用 | 全资源验证、实际函数绑定与身份，不改为路径/mtime 猜测 |
| `data/mesh/cellTopology.m`：tensor 实体展开、排序及 frame | 对 CG/H(div)/H(curl) 真实准备计时后研究 Grid 专用枚举 | canonical 实体 ID、取向、Piola/trace 消费者和 checkpoint 身份 |
| `utils/base/hash.m`：整份 payload 拼接后交给 MessageDigest | 对大记录测增量摘要 | 同字节流、shape/class/storage/endian、NaN 位和 signed zero；可选 hash 不是已证实的时间推进热点 |
| `common/integrate/OrthotopeRule.m` 等 tensor 构造 | 单轴填最终坐标/权重，减少中间 ndgrid | 各向异性、面/退化测度、顺序、实际 generate1d/sampleUnitAxis 阶段和 RNG |
| `common/interpolate/private/barycentricRows.m` | 查询/节点规模扫描后研究多遍行核或分块 | 最近距离缩放、补偿求和、节点再现、复数轴和极端差值，不以普通例子替代高阶测试 |
| `common/fem/polynomialTabulation.m`、`referenceValues.m` | 分开测冷构造与缓存参考表，再决定 C 核 | 值/梯度/Hessian、阶数/极端范围、实际 Element 阶段及高阶精度 |
| `common/lowrank/applySeparated.m` 的稠密块核 | 测少/多项、dense/diagonal、real/complex 完整压缩，比较 nnz | range-balanced 关联、后续 QR/SVD 与截断证书；稀疏不保证省内存 |
| `application/radiation/MmDgScheme.m:setFreeTransport/setScaling/compileUnitFieldData` | 研究角向 diagonal-plus-low-rank 结构和存储节省 | 原 1e-13 逐项阈值、行列缩放及角矩合同；未测峰值，不能直接改为近似作用 |
| `MmDgScheme.m:applyUnitFieldData` | 全部真实装配后，对实际相同矩阵研究多 RHS/载荷去重 | 按实际数值相等性判断，保留组合次序；斜面不能仅按速度符号分组 |
| `custom/dg/recipeAdjoint.m`、`recipeUpwind.m` 的边界载荷 | 测 boundary-only 路径，研究内部单元准备及局部因子复用 | 实际几何/tabulation/solve 阶段及边界回调，不据静态形状绕过 |
| `custom/sldg/private/polytopeTransfer.m:physicalValues`、`application/hyperbolic/SemiLagrangianAdvectionSolver.m` | 先测真实 tabulation；固定空间/位移的转移复用另立合同 | 交叠、积分、周期/首次入流和派生阶段；不以 departure-point 插值替换守恒转移，不引入无身份全局缓存 |

## 原生核、发布和最终门禁

当前只为一个已测纯数值 stencil 遍历引入可选 C 核，不创建 Backend/Operator 管理体系。构建使用显式选定编译器、R2018a interleaved complex API；已测 MinGW 路径禁用 fast-math 和浮点 contraction，不用 OpenMP、GPU 或持久原生分配。其它编译器/平台的性能及一致性须有自身证据，不能由 Windows 结果推断。

MEX 在访问前检查维度、索引、CSR/均匀分区、范围及容量；unsupported 存储/极端范围在自动模式回到 MATLAB，坏记录仍报错。显式 native 不静默伪装成已编译执行。tiny 负载保留 MATLAB；零作用、复数取消及溢出/下溢边界不得为了 native 覆盖率改变。

`buildUtilities/buildNativeKernels.m`、`packageToolboxArtifact.m`、`verifyInstalledPackage.m` 及 `.github/workflows/matlab.yml` 已纳入审查：

- 普通使用、测试及 portable 包不要求编译器；显式 native 测试必须有真实编译核。
- 打包保留可编辑 C 源，仅允许匹配当前 host 的可选 binary，核对 source/binary SHA 和 sidecar；外来未审查二进制不混入载荷。
- CI 独立 native conformance 是 package 前置项；新进程在外部工作目录核对安装包的源码解析、normal/transpose/adjoint 及指南入口。
- 当前 Windows binary import 仅 MATLAB 的 libmex/libmx 与系统 DLL，未发现额外编译器/OpenMP 运行时依赖。开发区修改 C 后须重编译；每次数值调用不重新 hash 源码，发布时由打包身份门禁兜底。

末轮修复了 `applyStencil.m` portable 路径的 product 跨列生命周期，以及 `GridPointLocator.m:mapToReference` 对 subnormal 间距的倒数溢出。前者恢复内联乘积，并按默认 sum 的输出类型生成标量填充值；后者仅在倒数非有限时逐轴除法，普通运算保留。最终相关 199 项、原生 8 项及更新后的定位/stencil 基准通过，原断言未放宽；完整 ALL 与覆盖率仍独立验收。

带核安装首次通过功能检查后，暴露 Windows 对已加载 DLL 的锁定，临时目录未能删除。安装验证器现仅按完整路径释放其 owned 安装目录内的 MEX，再卸载并检查二进制消失；不全局清类或其它 MEX。该构建脚本修复单独绑定新源码和安装/Analyzer 门禁，进行中的 ALL 保留其原始构建脚本 SHA，不改写历史报告。详见[构建收尾记录](../outputs/checks/accel-build-followup.json)。

最终验收已按冻结后的生产源码完成：完整 ALL 及原有覆盖率门槛、可选能力、显式 native 与无 MEX 回退、完整 FEM 元族/收敛目录、最终 Code Analyzer、依赖检查、两种 toolbox 打包与外部新进程安装、原生 Project，以及源码/交付载荷逐字节核对。安装验证器的后续清理修复单独绑定最终源码门禁；ALL 身份原样保留。早期 targeted 或上一轮完整测试的通过数不作为当前通过数；实际结果见[计划](plan.md)和[验收摘要](../outputs/checks/accel-summary.json)。

本轮没有“所有算法已最快”的结论。保留收益明确的局部实现，撤回无完整操作收益的候选，再以实际大规模方程的 profile、工作集和科学输出要求决定下一项优化。
