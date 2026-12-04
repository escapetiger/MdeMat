# DG–Hermite 等离子体求解器

当前 `DghsScheme` 与 `ApDghsScheme` 是一维空间、一维速度的 Hermite 展开，Poisson 路径使用周期约束。基类存在 `bc` 字段不代表这里已经实现 Dirichlet 电势/动理学流入边界。

## 标准 Hermite 表示

以温度 $T_0>0$ 的 Maxwellian–Hermite 基 $\psi_k(v)$ 展开

$$
f_h(x,v)=\sum_{k=0}^{N_h-1}D_k(x)\psi_k(v),\qquad
v\psi_k=\sqrt{T_0}\big(\sqrt{k+1}\psi_{k+1}+\sqrt{k}\psi_{k-1}\big),\quad
\partial_v\psi_k=-\sqrt{(k+1)/T_0}\psi_{k+1}. \tag{V1}
$$

`common.spm.hermiteSpace(d,n,temperature=T0)` 构造物理速度空间，其 `Basis` 是 Maxwell-Hermite 基；这里 d=1，`HermiteState.Dofs.D` 为 `Nx × Nh`，MATLAB 列 `k+1` 对应数学模态 $k$。`distribution` 将空间系数先评估，再使用速度基重构。末端采用截断 $D_{N_h}=0$。

模型的尺度约定是

$$
\varepsilon\partial_tf+v\partial_xf+E\partial_vf
=\tau_0^{-1}\partial_v(vf+T_0\partial_vf),\qquad
E=-\partial_xP,\quad-\partial_{xx}P=\rho-\rho_i,\quad\rho=D_0. \tag{V2}
$$

令 `custom.dg.AdjointAssembly` 的一维块为 $D_{11},D_{12},D_{21}$，并记 $T_a=\mathrm{multiplicationMatrix}(\mathrm{XDisc},a)$。标准线性子步为

$$
\varepsilon\dot D_k
=-\sqrt{kT_0}D_{21}D_{k-1}
-\sqrt{(k+1)T_0}D_{12}D_{k+1}
-\frac{k}{\tau_0}T_1D_k. \tag{V3}
$$

第一/末模态略去不存在的邻居。`setTransportTerm` 存储 `Dual12=-D12`、`Dual21=D21`、`Dual11=-D11`；`addFreeTransport/addCollision` 实现 V3，`M{1}=epsilon*I`。这里没有把可选 Hermite 滤波项计入连续碰撞算子。

电势及电场由

$$
\begin{bmatrix}
-D_{11}&D_{12}&c\\D_{21}&I&0\\\ell^T&0&0
\end{bmatrix}
\begin{bmatrix}P\\E\\\lambda\end{bmatrix}
=\begin{bmatrix}D_0-\rho_i\\0\\0\end{bmatrix} \tag{V4}
$$

给出；$c$ 是常数函数的系数，$\ell$ 是物理积分权，定义见 [P5](elliptic.md)。由第二行得到 $E=-D_{21}P$，消元的正椭圆矩阵为 $-D_{11}-D_{12}D_{21}$。罚项存在时 $D_{11}$ 的符号不能反转。

## 电场子步的严格三角解

冻结本子步的电场后，剩余系统是

$$
\dot D_0=0,\qquad
\dot D_k=\frac{\sqrt{k}}{\varepsilon\sqrt{T_0}}T_ED_{k-1},\quad k=1,\ldots,N_h-1. \tag{V5}
$$

设 $J_{k,k-1}=\sqrt{k}$，则全部模态堆叠向量 $d=D(:)$ 的生成元是

$$
H=J\otimes\frac{T_E}{\varepsilon\sqrt{T_0}}. \tag{V6}
$$

三个实际子步与完整矩阵方程一一对应：

$$
\begin{aligned}
\text{BE: }&(I-hH)d^+=d,\\
\text{中点: }&(I-\tfrac h2H)d^+=(I+\tfrac h2H)d,\\
\text{SDIRK2: }&(I-\gamma hH)y_1=d,\\
&(I-\gamma hH)y_2=d+(1-\gamma)hHy_1,\\
&d^+=d+h\big((1-\gamma)Hy_1+\gamma Hy_2\big),\quad\gamma=1-1/\sqrt2.
\end{aligned} \tag{V7}
$$

矩阵下三角，因而可以按模态由低到高代入求解，无需构造完整 $H$。每个隐式阶段必须在 `for k=2:nh` 中逐列更新；对所有列同时赋值会读取尚未更新的高阶依赖，漏掉 $h^2,h^3,\ldots$ 耦合。BE 和其他子步必须使用相同的 `epsilon` 因子。

`DghsScheme.step` 按 `tSplitName` 执行实际组合：`lie_trotter` 为线性整步后电场整步；`strang` 为线性半步、电场整步、线性半步。随后可选滤波、重解 Poisson，并记录完整 `[D,P,E]` 历史。二阶精度需要子步本身满足相应精度，参见 [T6](time-integration.md)。

## 平衡加权的 AP 表示

`ApHermiteState` 使用

$$
f_h=\sqrt{\rho_\infty}\sum_kD_k\psi_k,\quad
d_\infty=(\sqrt{\rho_\infty},0,\ldots)^T,\quad
E_{\mathrm{pert}}=\sqrt{T_0}\sqrt{\rho_\infty}\,Q,\quad
P_{\mathrm{pert}}=T_0\Psi/\sqrt{\rho_\infty}. \tag{V8}
$$

这一变量替换与原模型匹配要求平衡数据满足 $E_\infty=-\phi_\infty'$、$T_0\rho_\infty'=E_\infty\rho_\infty$。`Config.phiInf/rhoInf/sqrtRhoInf/EInf` 需要来自同一平衡；随意组合回调不自动产生平衡保持性质。

对 A/B 两种通量配置分别装配 $D^A,D^B$，令 $T_\infty=T_{E_\infty}$。代码的加权块为

$$
X_{12}^{A/B}=-\sqrt{T_0}D_{12}^{A/B}-T_\infty/(2\sqrt{T_0}),\quad
X_{21}^{A/B}=\sqrt{T_0}D_{21}^{A/B}-T_\infty/(2\sqrt{T_0}),\quad
X_{11}^{A}=\sqrt{T_0}D_{11}^{A},\quad X_{11}^{B}=-\sqrt{T_0}D_{11}^{B}. \tag{V9}
$$

`addFreeTransport` 的上邻块为 $\sqrt{k+1}X_{12}^A$，下邻块为 $-\sqrt{k}X_{21}^A$。碰撞对角块为 $-k\varepsilon T_1/\tau$，质量为 $\varepsilon I$，所以实际模态衰减率是 $k/\tau$。采用 `tau=epsilon*tau0` 时应同时检查 epsilon 与 tau 的缩放，不能只比较碰撞矩阵对角项。

设 $T_\rho=T_{\rho_\infty}$，AP Poisson 系统为

$$
\begin{bmatrix}
X_{11}^B&-X_{12}^B&c\\X_{21}^B&T_\rho&0\\\ell_w^T&0&0
\end{bmatrix}
\begin{bmatrix}\Psi\\Q\\\lambda\end{bmatrix}
=\begin{bmatrix}D_0-\sqrt{\rho_\infty}\\0\\0\end{bmatrix},\quad
\ell_w^T\Psi=\int_\Omega\frac{\Psi_h}{\sqrt{\rho_\infty}}dx. \tag{V10}
$$

`poissonGauge` 用 `common.fem.multiplicationMatrix(XDisc,1/sqrtRhoInf).'*XDisc.integrationWeights()` 构造 $\ell_w$，而非把两个函数的系数直接点乘。耦合时间推进使用 [T4–T5](time-integration.md)：未知量 `[D(:);Psi;Q;lambda]`；$P$ 只在第一高阶模态对应的 Q 块放入 $T_\rho$，$A$ 在密度块放入 $-I$，$B$ 就是 V10 的约束矩阵，$C=[-\sqrt{\rho_\infty};0;0]$。对应方法名保留原拼写 `addPoissonCoulping`。

分裂的非线性剩余电场子步为仿射三角系统

$$
\dot d=H_Q(d-d_\infty),\qquad
H_Q=J\otimes\frac{T_{\sqrt{\rho_\infty}Q}}{\varepsilon}. \tag{V11}
$$

`stepNonlinearBe/stepNonlinearSdirk2` 使用同一乘法投影；V7 将每次斜率 `H*y` 替换为 `H_Q*(y-dInf)` 即得到仿射公式。耦合路径的 `assembleL/assembleS/assembleF/updatePoissonCoupling` 则构造分块非线性矩阵与源项；部分平衡源项使用节点系数乘法。它们需要独立的时间收敛及平衡残差检验，不能仅凭分裂子步测试宣称两条路径完全等价。

| 公式/组件 | 代码入口 |
| --- | --- |
| V1–V2、重构与物理矩 | `HermiteState.distribution/updateHistory`、`VlasovScheme.setup` |
| V3 | `DghsScheme.setMassTerm/setTransportTerm/addFreeTransport/addCollision` |
| V4 | `DghsScheme.setPoissonLhs/setPoissonRhs/stepPoisson` |
| V5–V7 | `DghsScheme.stepNonlinearBe/stepNonlinearImp/stepNonlinearSdirk2` |
| V8 | `ApHermiteState.distribution/equilibrium/updateHistory` |
| V9 | `ApDghsScheme.setTransportTerm/addFreeTransport/addCollision` |
| V10、约束耦合 | `ApDghsScheme.poissonGauge/setPoissonLhs/addPoissonCoulping/stepLinearized/stepCoupled` |
| V11 | `ApDghsScheme.stepNonlinearBe/stepNonlinearSdirk2` |

`tests/regression/solvers/TestHermiteForce.m` 以五个 Hermite 模态、非单位 epsilon 和非对角空间力矩阵，对每种电场阶段与独立 Kronecker 全局方程求解结果比较；还检查 AP 仿射平衡固定点、加权物理 gauge 以及标准 Vlasov 与正椭圆 Poisson 的符号一致性。它验证上述代数实现，不证明连续模型正性、滤波后能量守恒或任意 epsilon 下 AP 收敛；这些仍需指定极限尺度、网格/步长及误差指标的数值研究。

## 应用问题记录、物理诊断与独立验证

`mdemat.application.plasma.problem(xSpace,vSpace,initial,tFinal,dt,method='ap'|'dghs',config=...)`
记录空间、Hermite 表示、初值及尺度；`initial(X,nh)` 返回 `nh × N` 模态样本。
`solve(problem,observe=...,callback=...)` 调用原 DGHS/APDGHS 的初始化、Poisson、线性/碰撞、电场和滤波步骤；默认不构造图形、分析器、计时器或输出文件。
AP 入口要求原有的节点型空间平衡乘积形式；标准 DGHS 可使用节点型或模态型空间。
速度基在入口处验证为按 $k=0,\ldots,N_h-1$ 排列的归一化 Hermite 基与中心位于零的 Maxwellian 之积。
Hermite 自变量必须为 $v/\sqrt{T_0}$；显式 `config.T0` 必须是正、有限、实数标量，并与速度表示温度一致。
普通 Legendre 空间、未归一化/错缩放 Hermite 或不同温度组合会在问题构造时拒绝，而不是延迟到推进时访问不存在的 `.Rhs`。
问题记录顶层使用封闭 schema，未知、缺失字段或不匹配的模型/版本均拒绝；`config` 内部允许开放扩展元数据。
速度模型仍在实线上，`nh` 是谱截断；`config.vBBox` 指定绘图与显式物理 `F` 评估的有限速度区间，
不改变 Hermite 演化模型或矩诊断的积分域。`F` 的评估使用该截断区间上的正 Gauss–Legendre
积分权与物理空间权，区别于全实线或 Maxwellian 加权的系数范数，定义见 [采样评估](assessment.md)。

物理诊断在空间积分节点先重构函数，禁止把一般空间系数直接相乘。
令 $s=\sqrt{\rho_\infty}$，标准 DGHS 取 $s=1$，则

$$
\mathcal M=\int sD_0\,dx,\qquad
\mathcal P=\sqrt{T_0}\int sD_1\,dx,\qquad
\mathcal K=\frac{T_0}{2}\int s(D_0+\sqrt2D_2)\,dx. \tag{V12}
$$

`updateHistory` 用物理 Jacobian 和体积积分权评估 V12；截断中缺少的高阶模态取零。
标准 DGHS 的 `potentialEnergy` 为 $\int E^2/2$；AP 历史保留缩放量 $\int E_{pert}^2/(2T_0)$。
两者的 `totalEnergy` 均为各自已存储动能和场诊断之和。因此 AP 的这个字段在非单位温度下不能直接当作未缩放物理总能量；零背景场时，未缩放场能需将其 `potentialEnergy` 乘 $T_0$。
非均匀外部平衡还需计入背景势作用，不能直接套用均匀无碰撞能量守恒。

| 独立应用参考 | 验证入口和范围 |
| --- | --- |
| 非单位温度均匀 Maxwellian $M_{T_0}$ | `TestApplicationPlasma.homogeneousMaxwellianIsStationary`；两种方法、$T_0=0.7,1.5$，直接比较 Gaussian 公式、物理质量和动能 |
| 均匀二阶 Hermite 碰撞模态 | `collisionRelaxationHasIndependentSecondOrderTimeReference`；$D_2=0.1e^{-2t/\tau}$，$\varepsilon=1,\tau_0=\tau=0.3$，时间步减半要求误差至少缩小三倍 |
| 平移 Gaussian 的速度谱截断 | `shiftedGaussianConvergesWithHermiteTruncation`；$N_h=3,5,8$，速度样本区间 $[-4,4]$，直接比较 $M_1(v-0.4)$，每次截断误差至少缩小十倍 |
| 连续 Poisson 场及非线性质量 | `poissonCouplingMatchesContinuousFieldAndPreservesMass`；$\rho=1+0.02\cos x,\rho_i=1$ 的参考 $P=0.02\cos x,E=0.02\sin x$，随后进行真实场耦合推进 |
| 非均匀连续平衡的空间一致性 | `nonuniformContinuousEquilibriumConvergesUnderSpatialRefinement`；$\rho_\infty=e^{0.1\cos x}$，固定时间步、P1 空间单元数加倍，细网格误差界 `2e-3`，要求误差缩小至少 `2.5` 倍；以最新集中证据确认 |
| 三种 Hermite 滤波 | `hermiteFiltersDampOnlyUnresolvedModes`；`hou-li/tc/quasi-tc` 检查高阶模态衰减和零阶质量，未把它们当作物理碰撞或能量守恒 |

平移 Gaussian 的参考系数来自生成函数，而非内部离散矩阵：

$$
M_{T_0}(v-u)=M_{T_0}(v)
\sum_{k=0}^{\infty}\frac{(u/\sqrt{T_0})^k}{k!}
\operatorname{He}_k(v/\sqrt{T_0}),\qquad
D_k=\frac{(u/\sqrt{T_0})^k}{\sqrt{k!}}. \tag{V13}
$$

均匀无碰撞场景无空间或时间演化误差，因而可单独观察 Hermite 截断。
非均匀场景取 $T_0=\varepsilon=1$、$\tau=0.4$，
$\phi_\infty=-a\cos x$、$E_\infty=-a\sin x$、$\rho_i=\rho_\infty+a\cos x$，
从连续关系得到静态 $f_\infty=\rho_\infty M_1$，没有用内部矩阵制造体源。
其时间步固定为 `0.002`、终止时间 `0.02`，空间单元数为 `8/16`；这是非均匀平衡一致性检验，不是小 $\varepsilon$ 渐近定理。
这些测试面向所列有限尺度和周期模型，不证明一般非均匀平衡、耦合/分裂路径完全等价、完整相空间正性或任意 $\varepsilon\to0$ 下的 AP 定理。

## 可选滤波与研究入口

令 $\eta_k=k/N_h$（数学模态 $k=0,\ldots,N_h-1$），保留区 $\eta_k\le c$ 的乘子为一，其余为

$$
\sigma_k(h)=\exp[-\beta\eta_k^\gamma g(\eta_k,a h)],\qquad
 g_{\mathrm{HouLi}}=1,\quad g_{\mathrm{tc}}(\eta,z)=z,\quad
 g_{\mathrm{quasi}}(\eta,z)=z^{1-\eta^\gamma}. \tag{V14}
$$

`common.spm.filterWeights` 统一实现该滤波公式；应用显式提供 `timeScale`：DGHS 取 $a=1$，APDGHS 保留其无量纲约定 $a=\varepsilon$。`tc` 是生成元 $-a\beta\eta_k^\gamma$ 的精确指数流，满足 $\sigma(h/n)^n=\sigma(h)$。`quasi-tc` 保留[原论文的式 (30)–(31)](https://arxiv.org/html/1712.06433v2)，时间因子必须放进指数；对每个保留的 $\eta_k<1$，$h\to0$ 时乘子趋一。它不满足固定生成元的精确半群律，不能把其步长加密当作同一个连续滤波模型的时间收敛。Hou–Li 则是每步固定阻尼。保留低模态不等于完整离散总能量守恒。

DGHS 要求两个分裂因子，电场因子支持 BE/隐式中点/SDIRK2；AP 分裂电场因子支持 BE/SDIRK2。未知组合在构造时拒绝，避免声明的方法与执行路径不一致。AP 的原耦合路径继续保留。

精度研究统一使用具名 options；相邻 JSON 给出默认值，`configFile` 可提供个人数据，显式参数具有最终优先级。省略和显式 `[]` 不等价，空值只在该参数允许时有明确含义。数值规模、扫描和输出完全由当前 options 决定，不再存在隐式短程模式。例如在 plasma 示例目录：

```matlab
result = plasmaConvergenceStudy(meshType="unstructured",resolution=4,modes=4, ...
    finalTime=.002,dt=.001,cfl=[],verbosity=0,epsilon=1,tau0=10,levels=2);
state = result.State;
tables = result.Tables;
```

正常路径保留全部扫描、分析和返回表；默认不生成检查点或导出文件，只有非空 `outputDirectory` 启用写入。`plot=false` 保留计算与结果。时间／阶数／参考研究的 `modelVariant="ex01ldh"` 使用 `[0,L]` 和默认波数 $\kappa=2\pi/L$；`"ex01ldi"` 使用 `[-L,L]` 和默认 $\kappa=\pi/L$。两种默认均覆盖完整周期，使初始扰动满足端点一致和净电荷相容；显式 `waveNumber` 保留用户给定值及实际模型约束。研究缓存通过 `saveStudyState` 保存模型身份，通过 `loadStudyState` 比较同一身份、参数、空间及实际终点时间；模型变体、实际网格家族与种子都是身份的一部分，没有身份的文件不会静默作为已验证参考。文件名只是定位信息，不代替科学身份验证。六个数值示例的平衡导数使用明确的三角函数与链式法则，不需要 Symbolic Math Toolbox。

非均匀示例还显式配置 $\rho_i=\rho_\infty+\phi_\infty''$，使背景满足这里的 Poisson 符号，而不是继续声明常数离子背景。对于 $\phi_\infty=0.2\sin(\kappa x)$，修正为 $\rho_i=\rho_\infty-0.2\kappa^2\sin(\kappa x)$；对于 $0.1(1-\cos\kappa x)$，为 $\rho_i=\rho_\infty+0.1\kappa^2\cos\kappa x$。完整周期上曲率积分为零；Boltzmann 归一化与整周期余弦扰动共同保证总电荷相容。这是预设的物理数据定义，研究缓存 `DefinitionRevision=4` 明确拒绝与该定义不符的参考。

## Hermite 隐式阶段的共享三角递推

单位质量的力阶段满足

$$
Y_1=b_1,\qquad
Y_k=b_k+a\,T\bigl(Y_{k-1}-E_{k-1}\bigr)r_{k-1},\quad k=2,\ldots,N_v.
$$

`DghsScheme`、`ApDghsScheme` 的 ODE 阶段回调和结构化时间方法使用的
`HermiteForceStageSolver` 共用私有数学核 `solveHermiteStage`。普通情形用空平衡
表示 $E=0$，避免为每次 ODE 阶段分配零系数场；AP 情形仍传入其物理平衡
$E$。该共享仅合并相同的下三角代数递推，不改变时间方法族、阶段覆盖点或
原始残差验收。`TestHermiteStageRecurrence` 用完整稀疏块三角系统作独立数值
参照，并保留不兼容质量矩阵的拒绝测试。

## 可替换的空间乘子阶段与原生网格积分

`DghsScheme.Multiplier` 和 `ApDghsScheme.MultAmb` 是实际算法阶段，接收标量物理场回调并返回空间乘法矩阵。`stepFrozenForce` 始终使用相应阶段返回的矩阵；AP 的 `addPoissonCoulping` 与 `setPoissonLhs` 也通过 `MultAmb` 装配其系数乘子。研究方法可以替换这两个阶段，例如提供具有非对角耦合的空间矩阵；时间阶段继续对该矩阵执行 V5–V7 或 V11 的完整三角递推。不能在电场子步中绕过已绑定的乘子阶段、直接调用某个默认装配实现。

默认原生区间单元的乘子采用物理质量归一化：

$$
(M_K)_{ij}=\int_K\overline{\phi_i}\phi_j\,dx,\qquad
(B_K[c_h])_{ij}=\int_K\overline{\phi_i}\,c_h\,\phi_j\,dx,\qquad
T_{c_h}|_K=M_K^{-1}B_K[c_h]. \tag{V15}
$$

当试验函数、检验函数和系数场的次数均不超过 $p$ 时，被积函数的次数至多为 $3p$。私有 `nativeMultiplier` 作为默认 `Multiplier`/`MultAmb` 绑定，显式采用精确次数至少为 `max(2*p+2,3*p)` 的正 Gaussian 规则。只依赖默认双基函数的 `2*p+2` 规则，不能保证四次系数乘子的精确性。常数或逐单元常数仍复用已有的公共乘法矩阵路径。显式 reference expansion 保留其已验收的自有体积规则和批量采样约定；用户替换的阶段自行维护其积分合同。

私有 `coefficientField` 把接受态的标量有限元系数提供给该阶段。对于原生 `Grid` 或 `Triangulation` 区间单元，它在调用者实际传入的物理坐标处定位所属单元，再使用该单元的仿射映射和基函数重构 $c_h$；不假定采样数量、顺序或网格均匀性。体积 Gauss 点位于单元内部，因而不平均 DG 双迹。若明确查询内部界面，回调选择右迹；物理右端点采用最后一个单元的值。仅局部系数向量在采样时转为稠密数据，接受态存储与稀疏算子不变。

AP 节点乘积 `sqrtRhoInf.*Q` 在此指节点乘积形成的有限元插值系数，`coefficientField` 重构该次数不超过 $p$ 的离散场。它不等同于任意位置上两个次数为 $p$ 的重构函数的精确连续乘积；改变为后者会改变原有离散算法及积分次数，不能在网格支持重构中静默替换。

`TestHermiteForce.nativeFieldsPreserveReplaceablePhysicalMultiplierStages` 同时检查原生网格中回调的真实物理采样、标准/AP 非对角自定义乘子和完整三角系统，保持 `5e-13` 比较界。`nativeDefaultMultiplierRetainsCubicAndQuarticExactness` 还用独立闭式积分 $\int_0^1(1+x^p)x^{2p}\,dx=1/(2p+1)+1/(3p+1)$ 验证 $p=3,4$ 的默认乘子，并与独立高阶积分装配的完整三角系统比较。此验证约束离散乘法及阶段组合，不替代 PDE 的空间、时间或物理极限研究。
