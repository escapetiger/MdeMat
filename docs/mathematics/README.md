# 数学模型与代码定位

这里记录实际实现的离散方程。公式编号是定位锚点，方法名是实现入口；更改离散符号、缩放、边界或时间推进时应同时更新对应公式。

| 内容 | 文档 | 实现 |
| --- | --- | --- |
| 数学数据、索引布局、图与网格合同 | [data.md](data.md) | `mdemat.data`、数值 owner 的边界 |
| 线性与非线性代数方程、Krylov/残差合同 | [linear-and-nonlinear-solves.md](linear-and-nonlinear-solves.md) | `common.linalg`、`common.optimize` |
| 固定点、Newton、Newton–Krylov 与预条件/收敛合同 | [optimize.md](optimize.md) | `common.optimize`、`common.linalg.solveKrylov` |
| 统一有限元的 dual、物理装配、约束、标量/向量/导数元及 Hermite 内积 | [finite-elements.md](finite-elements.md) | `common.fem`、`common.spm`、`custom.dg/sldg` |
| FEM 制造解、实际网格收敛及范数缩放的混合稳定性检查 | [fem-validation.md](fem-validation.md) | `application.femConvergence`、`buildUtilities/verifyFemConvergence` |
| 独立 FEM/SPM 表示、谱微分和定制组件边界 | [method-systems.md](method-systems.md) | `common.fem/spm`、`custom.dg/sldg/kinetic` |
| ODE 研究与几何／角向 fixture 的诊断边界 | [utility-studies.md](utility-studies.md) | `toolbox/examples/ode`、`tests/helpers/methodDemos` |
| 基、插值/投影、概率/几何积分、符号生成 | [functions-and-quadrature.md](functions-and-quadrature.md) | `data.function`、`common.interpolate/integrate/linalg/spm/symbolic` 与实际空间投影 |
| 周期持久化/细化、运行进度与精度表恢复 | [observation-and-mesh.md](observation-and-mesh.md) | `common.geometry`、`custom.execution`、`utils.io/analyze` |
| 线段交点、物理距离容差与周期候选匹配 | [geometric-queries.md](geometric-queries.md) | `common.geometry` |
| Poisson、LDG/PDG 消元、周期约束 | [elliptic.md](elliptic.md) | `mdemat.application.elliptic` |
| 变系数张量、漂移、反应与混合 D/N/R 椭圆 | [general-elliptic.md](general-elliptic.md) | `custom.dg.LdgEllipticAssembly`、`application.elliptic.*EllipticSolver` |
| 容量/反应扩散、时变边界与接受态 | [general-diffusion.md](general-diffusion.md) | `application.parabolic.HeatSolver/LdgReactionDiffusionSolver` |
| 非线性/系统守恒律、单次 canonical 通量与 CFL | [conservation-laws.md](conservation-laws.md) | `custom.dg.ConservationLawAssembly`、`application.hyperbolic.ConservationLawSolver` |
| 势函数退化扩散与真正双重守恒 LDG | [doubly-conservative-diffusion.md](doubly-conservative-diffusion.md) | `custom.dg.DoublyConservativeLdgAssembly`、`application.parabolic.DoublyConservativeDiffusionSolver` |
| 迎风与半拉格朗日输运、扩散 | [transport-diffusion.md](transport-diffusion.md) | `mdemat.application.hyperbolic`、`mdemat.application.parabolic` |
| 辐射宏矩重构、速度耦合、epsilon 缩放与公共使用域 | [radiation.md](radiation.md) | `mdemat.application.radiation` |
| Hermite 等离子体、Poisson、电场三角递推 | [plasma.md](plasma.md) | `mdemat.application.plasma` |
| 普通 ODE、守恒变量、残差 DAE 与受约束工作区 | [time-integration.md](time-integration.md) | `common.ode`、`common.dae`、`common.execution` |
| 物理采样、分量范数与收敛阶 | [assessment.md](assessment.md) | `common.fem` 采样、`utils.analyze` 归约、应用层分布重构 |
| 低秩加权度量、动态秩及输运消费者 | [low-rank.md](low-rank.md) | `mdemat.common.lowrank` |
| 有限差分的物理符号与既有一维边界载荷 | [finite-difference.md](finite-difference.md) | `mdemat.common.fdm` |
| 谱微分数值范围、求积构造与局部数据复用 | [spectral-and-quadrature.md](spectral-and-quadrature.md) | `common.spm/integrate` |
| 任意节点、多维差分、ghost 与边界方程 | [fdm.md](fdm.md) | `common.fdm` 与显式应用消费者 |
| 独立无限介质输运参考 | [reference-transport.md](reference-transport.md) | `third_party/ganapol` |

公共记号：空间维数为 $d$，单元数为 $N_e$，局部自由度为 $N_l$，全局自由度为 $N_g$；只有 L2 独立单元布局满足 $N_g=N_eN_l$。不连续空间为

$$
V_h=\{u_h:u_h|_K\in\mathcal Q_p(K)\text{ 或 }\mathcal P_p(K)\},\qquad
u_h|_K=\sum_{a=1}^{N_l}U_{K,a}\phi_a\circ F_K^{-1}. \tag{N1}
$$

`orthotopeExpansion(d,p)` 的 `p` 是实际次数，每方向基函数数为 `p+1`，
`pattern="P"/"Q"` 决定编译展开的多项式截断。`Space(mesh,element)` 对 L2 元保持原来
局部模式优先、单元其次的独立编号；协调/非协调元通过相应 canonical entity dual 拼接。
系数为 `Ng × nFields`，内在向量分量属于元的 ValueShape，不增加系数列。
`U(:)` 依次排列整个第一场、第二场，不能按节点交错解包。
节点、Hermite jet、法向/切向矩具有不同 dual，不能都解释为点值。

| 数据 | 数组形状 |
| --- | --- |
| 函数回调的坐标 `x` | `d × Npoints` |
| 多分量函数回调结果 | `Ncomponents × Npoints` |
| 空间系数 | `Ng × nFields`；内在值分量与场列分离 |
| `XDisc.eval(xRef, coefficients)` | `(Ne*NpointsPerElement) × Ncomponents` |
| 速度基函数值 | `NvelocityDofs × NvelocityPoints` |
| 重构分布函数 | `NspacePoints × NvelocityPoints` |

以下 N2 专指保留的标量编译仿射 DG 展开。一般 recipe 的物理-dual 基还包括 geometry/jet/Piola/方向变换，
其质量由 `assembleMass`/`cellTabulation` 给出，不能仅按行列缩放猜测。
参考积分节点为 $(\xi_q,w_q)$，$B_{aq}=\phi_a(\xi_q)$。该展开的局部质量为

$$
\widehat M=\overline B\operatorname{diag}(w)B^T,\qquad
M_K=|\det J_K|\widehat M. \tag{N2}
$$

编译展开中实际 Element 的 `solveMoments/projectSamples` 施加参考质量矩阵逆；`custom.dg.AdjointAssembly/UpwindAssembly` 返回系数空间中的质量归一化算子。
原生 recipe 的相同 DG 方法也显式解实际单元质量；`projectField` 则求解物理质量投影，连续空间使用全局一致质量。因此时间推进通常使用单位质量，辐射及等离子体中的 `M` 另表示物理缩放。不要再次对这些算子应用空间质量逆。

`common.fem.scatterMatrix/scatterVector` 负责局部到全局索引和重复项累加；定制 DG 的体积分在 `assembleConstantVolumeMatrix/assembleVolumeMatrix` 中，面通量在 `assembleConstantFluxMatrix/assembleFluxMatrix` 中。`common.fem.multiplicationMatrix(space,a)` 表示系数空间的乘法投影 $M^{-1}M_a$（L2 时逐单元为 $M_K^{-1}\int_K\overline{\phi_i}a\phi_j\,dx$），通常不同于节点系数逐点相乘。`custom.dg.WeightedAdjointAssembly` 是带 `weight/dWeight` 的一维加权派生装配；当前 AP Hermite 求解器使用普通 `AdjointAssembly` 加显式平衡电场乘法项。

Galerkin 测试函数采用复共轭：体积项、面通量、半拉格朗日转移及边界载荷均含 $\overline{\phi_i}$，试函数仍为 $\phi_j$。因此统一换基 $\phi'_i=i\phi_i$ 后系数 $U'=-iU$ 表示同一物理函数，质量归一化矩阵不变，载荷变为 $-i$ 倍；`TestComplexGalerkinGauge` 对 nodal/modal、回调/常数路径、加权算子和半拉格朗日边界分别验证此协变关系。物理积分 $\ell^TU=\int u_h\,dx$ 仍是对系数的线性函数，$\ell$ 不含测试函数共轭，周期 gauge 的下行使用非共轭转置。

`WeightedAdjointAssembly` 的第一行表示 $A^*=-c\partial_x(a\,\cdot)/a$，第二行表示 $A=c\,a\partial_x((\cdot)/a)$，因此权重恒为一时第一行与普通 `AdjointAssembly` 的符号相反。`AdjointAssembly` 的 tensor callback 返回 `d^2 × points`（列主序矩阵分量），标量样本解释为各向同性张量；常张量 callback 的所有块和 Dirichlet 载荷均与数值张量路径相等。变张量的 `G21` 定义为对 $D\,u$ 的保守弱导数，含面上 $Dn$ 系数，不能直接称为一般变系数的 $D\nabla u$；专用扩散入口使用显式常数/分片常数张量，并明确声明 advective 形式。

这些文档说明离散定义和已有回归所覆盖的行为；类名中的 AP、滤波器名称或一个算例的成功，不构成所有参数下稳定性、守恒、正性或渐近保持性的证明。


完整应用按数学问题位于 `toolbox/examples`：[ellipticStudy](../../toolbox/examples/elliptic/ellipticStudy.m)、[diffusionStudy](../../toolbox/examples/parabolic/diffusionStudy.m) 和 [manufacturedBurgersStudy](../../toolbox/examples/hyperbolic/manufacturedBurgersStudy.m) 组织各自适用的空间、时间、联合精度、边界及 benchmark，内部共享 `mdematstudy.pdeStudy`。源码 [unifiedFiniteElementsExample](../../tests/helpers/methodDemos/fem/unifiedFiniteElementsExample.m) 保留 CG、Morley、RT、Nédélec 和原生 DG 的小规模方法验收，不属于安装应用或 GUI；相关库 API 与数学定义不变。具体问题范围见[算例说明](../examples.md)。

`toolbox/doc` 保留 API 教程：`FunctionsAndQuadrature()` 对比点样本最小二乘与模态矩投影，并返回各自系数和测度；`ApplicationSolvers()` 示范等离子体/辐射应用 API 与独立均匀参考；`RuntimeReports` 演示显式运行观察，`TableFiles` 演示含未定义收敛阶的表恢复。文档和教程不再作为一般 PDE 算例的实现依赖。新入口默认无图、无文件，旧研究的原有默认合同仍以各入口帮助为准。

研究示例使用一套公开具名 options；相邻 `<entry>.options.json` 给出默认数据，个人 `configFile` 和显式选项依次覆盖，GUI 使用同一参数声明与数据。数值规模、时间和扫描直接使用当前 options，不提供隐藏短程模式。入口已采用明确物理名称，调用前加入相应问题目录即可。默认不绘图、不写文件；非空 outputDirectory 才启用导出。统一结果中 Tables 保存表，Report 保存报告，Details 保存特有数据和 `Options` 来源身份。误差/矩、物理时间与参考身份始终随表保存；源码审查、有限分辨率验证和完整研究收敛不能互相替代。

数值研究的尺度、时空误差隔离、边界及状态解释见[精度研究合同](accuracy-studies.md)。
