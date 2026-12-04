# Poisson 的 LDG 与 PDG

连续问题采用正椭圆符号：

$$
-\Delta u=f\quad\text{in }\Omega,\qquad q=\nabla u. \tag{P1}
$$

面向数值内核的新入口将问题数据与离散空间显式分开：

```matlab
problem = mdemat.application.elliptic.poissonProblem(@(x) -2+zeros(1,size(x,2)), ...
    boundaryType="dirichlet", boundaryValue=@(x) x(1,:).^2);
[solution, report] = mdemat.application.elliptic.solvePoisson(problem, space, method="ldg");
values = space.eval(referenceNodes, solution.U);
gradients = space.eval(referenceNodes, solution.Q);
```

`poissonProblem` 只持有物理源项和边界数据，`space` 是调用方构造的 FEM 离散空间；`method="pdg"` 选择消元系统。`solvePoisson` 直接组合custom.dg 的定制装配与 common.fem/linalg 数值核，不构造 `Scheme/State/Config/Visualizer`。返回的 `solution` 是全部系数的纯记录，`report` 含独立残差、物理均值、周期相容性积分、乘子、规模与阶段时间，不持有可变空间/工作区句柄。

`bc=[]` 选择周期配对；非空 `bc(x)` 选择 Dirichlet $u=g_D$。`exact.U/Q` 仅用于分析和绘图，可以省略。$U\in\mathbb R^{N_x}$，$Q\in\mathbb R^{N_x\times d}$。`Q(:,r)` 是第 $r$ 个正梯度分量。参考梯度回调应返回 `d × Npoints`，而非其转置。

令 `custom.dg.AdjointAssembly.assemblePair(I)` 返回的块为 $D_{ab}^{(r)}$。具体定义是质量归一化的“面通量减体积分”，不是直接采用连续微分矩阵：

$$
D_{12}^{(r)}=G_{F,12}^{(r)}-G_{V,12}^{(r)},\quad
D_{21}^{(r)}=G_{F,21}^{(r)}-G_{V,21}^{(r)},\quad
D_{11}^{(r)}=G_{F,11}^{(r)}. \tag{P2}
$$

`xPenaltyType` 是 $2\times2$ 的通量选择表；默认 `{'boundary','right';'left',''}` 使用成对左右单边通量，并在 Dirichlet 边界提供必要罚项。`central`、`all/allw`、`boundary/boundaryw` 的系数由 `computeInternalFluxPenalty`、`computeDirichletBoundaryFluxPenalty` 给出；改变这些选项会改变 $D_{11}$ 和伴随块，不能把所有配置都称为同一个对称内罚方法。

`D11` 的内部自身块为负、邻居块为正，是负跳跃生成元。因此正椭圆方程必须对它取负；扩散方程直接使用其负耗散符号。LDG 的实际线性系统为

$$
\begin{aligned}
-\sum_rD_{11}^{(r)}U-\sum_rD_{12}^{(r)}Q_r
 &=F+\sum_rb_{11}^{(r)},\\
-D_{21}^{(r)}U+Q_r&=b_{21}^{(r)}.
\end{aligned} \tag{P3}
$$

$F=\mathrm{projectField}(\mathrm{space},f)$，$b_{ab}^{(r)}=\mathrm{AdjointAssembly.assembleBoundaryPair}(I,g_D)_{ab}^{(r)}$；周期情形这些边界载荷为零。完整未知量是 `[U;Q1;...;Qd]`，总长度 $(d+1)N_x$。`LdgScheme.step` 保留 `reshape(W,Nx,d+1)` 的全部 `2:end` 列。

消去 $Q_r=D_{21}^{(r)}U+b_{21}^{(r)}$ 得

$$
K U=F+b_E,\quad
K=\sum_r(-D_{11}^{(r)}-D_{12}^{(r)}D_{21}^{(r)}),\quad
b_E=\sum_r(D_{12}^{(r)}b_{21}^{(r)}+b_{11}^{(r)}). \tag{P4}
$$

`custom.dg.EllipticAssembly.assembleMatrix(I)` 返回的是 **$G=-K$**，即扩散生成元；`PdgScheme` 对它取负得到 $K$，并将 `assembleVector` 返回的 $b_E$ 加到右端。这个符号也解释了扩散求解器为什么直接使用 $G$。Dirichlet 的 `assembleVector(field,g_D)` 依据本次 field 重新构造所需的 $D_{12}$；不依赖先调用 `assembleMatrix`，也不复用其它系数留下的边界矩阵。

研究入口的 `LdgScheme.step` 对 P3 的单位辅助块执行 P4 的精确 Schur 消元，求出 $U$ 后重构全部 $Q_r$。这只改变线性代数工作量，原混合矩阵 `A` 和右端 `b` 仍保留，最终用它们检查完整混合残差。`LastSolveReport.Branch` 区分 `ldg-schur` 与 `ldg-full-mixed`；后者用于调用方显式替换辅助块的情形。默认研究求解使用稀疏直接法，调用方仍可显式设置线性求解策略。报告同时记录原系统规模、实际求解规模、残差与线性统计，不能仅凭运行时间推断采用了哪条分支。

周期问题要求相容性 $\int_\Omega f\,dx=0$，并额外指定零均值。设常数函数系数为 $c\in\mathbb R^{N_x}$，物理积分权为

$$
\ell_{K,a}=|\det J_K|\sum_qw_q\phi_a(\xi_q),\qquad
\int_\Omega u_h\,dx=\ell^TU. \tag{P5}
$$

质量归一化方程的增广形式是

$$
\begin{bmatrix}K&c\\\ell^T&0\end{bmatrix}
\begin{bmatrix}U\\\lambda\end{bmatrix}
=\begin{bmatrix}F\\0\end{bmatrix}. \tag{P6}
$$

LDG 将 $c,\ell$ 在梯度对应位置补零。非均匀网格上 $c$ 和 $\ell$ 不相同，不能使用 `c.'` 代替物理均值行。单纯解增广系统时，乘子能够吸收不相容载荷的常数分量，因此可解性不代表原周期 PDE 的相容性。两个公开计算入口和两个 Scheme 都在求解前检查

$$
|\ell^T F|\leq \tau_{\rm compat}\,\|\ell\|_1\|F\|_\infty. \tag{P7}
$$

右端尺度不加人为的绝对下限，所以把整个载荷乘以很小常数不会隐藏相对相容性缺陷；零载荷对应零缺陷。实际验收先用 $\ell$ 和 $F$ 的最大实/虚分量分别归一化，再计算 P7 的同尺度积分与范数，避免有限复数的模或物理中间乘积溢出而错误拒绝合法零均值载荷。报告保留缩放积分、缩放尺度和两个分量尺度；原物理 `Integral/Scale` 不可表示时允许其为非有限诊断量，不能反过来支配缩放验收。超过阈值时抛出 `mdemat:elliptic:IncompatiblePeriodicForce`，而不是把非零乘子当作有效周期 PDE 解。通过检查的离散系统仍保留 P6，以固定零物理均值并吸收舍入尺度的缺陷。

| 公式 | 代码入口 |
| --- | --- |
| P1、边界类别 | `PoissonScheme.configure` |
| P2、通量选择 | `AdjointAssembly.assemblePair`、`computePenalty` 及其体/面装配方法 |
| P3、未知量形状 | `LdgScheme.setLhsTerm/setRhsTerm/step` |
| P4、消元、符号 | `LdgScheme.step`、`EllipticAssembly.assembleMatrix/assembleVector`、`PdgScheme.setLhsTerm/setRhsTerm` |
| P5–P6、周期增广 | `LdgScheme.setLhsTerm`、`PdgScheme.setLhsTerm` |
| P7、相容性验收 | `mdemat.application.elliptic.internal.periodicCompatibility` |
| P2–P6、独立数值入口 | `mdemat.application.elliptic.poissonProblem/solvePoisson` |

不对称单纯形网格上的非多项式周期源项还要先解决投影求积误差。
`elliptic.internal.projectSource` 逐次提高 Gaussian exactness，直到完整 L2 投影在
原相容阈值所需的相对精度内收敛，再执行 P7；不减去数值均值、不放宽 P7。
未能在声明上限内解析的源项明确报 `SourceQuadrature`，可细化网格或提供已解析的源数据。
compiled tensor 的原 moment 路径及非周期默认投影保持原合同。

## 法向罚通量与离散能量

通量 switch 的标量返回值 $p_{11}=\operatorname{sign}(b\cdot n)\tau$ 仍带方向。
实际矢量跳跃通量必须先转换为

$$
p_{11,r}=\operatorname{sign}(b\cdot n)\,p_{11}\,n_r=\tau n_r.
$$

因此单位系数惩罚收缩为 $\tau\sum_r n_r^2=\tau$，SPD 张量对应
$\tau n^TAn\ge0$；同样的法向分量必须用于非齐次边界载荷。
不能把一个带向的标量复制到每个坐标方向再收缩，那样会产生可负或相消的
$\tau\operatorname{sign}(b\cdot n)\sum_r n_r$，使合法三维单纯形系统出现零模。
`recipeAdjoint` 和 compiled 的常量/pointwise 路径使用同一法向规则；D12/D21、
时间方法及多项式阶数保持原定义。`TestDgNormalPenalty` 检查二维/三维物理质量下的
正能量、唯一性、多项式 patch、扩散衰减，以及行和为负但仍 SPD 的张量。

回归入口为 `tests/regression/solvers/TestSolverContracts.m`：独立多分量解包、二维制造解 $u=x^2+2y^2+3x-4y+1/2$（$f=-6$、$q=(2x+3,4y-4)$）、LDG/PDG 一致性与非均匀网格周期零均值。制造解同时检查梯度符号与两个分量，避免仅比较两个可能共享错误的实现。

`TestPoissonInterface` 对纯入口分别验证一维/二维 Dirichlet 制造解、非均匀周期四次制造解、全部梯度分量、离散不相容载荷拒绝，以及三层网格上独立高阶物理积分测得的正弦解收敛。`residualTolerance` 与相容性阈值是求解验收配置，参考解不属于求解输入。

`TestDgAssemblyIdentities` 还直接代入解析多项式验证体/面弱形式，并用弱梯度核内的末单元最高 Legendre 模态验证边界罚项的耗散符号。只有制造解连续时跳跃为零，无法暴露反号罚项。内部单元集合为空时显式跳过装配，避免将空选择误当作整个网格重复添加通量。

## DG 方法之间的公共合同

`AdjointAssembly.assemblePair` / `assembleBoundaryPair` 返回按分量组织的算子对和边界对。
`WeightedAdjointAssembly` 保留这两个普通操作；新增权重的数学问题分别用
`assembleWeightedPair` / `assembleWeightedBoundaryPair` 表达。其真实加权阶段为
`assembleWeightedVolumeMatrix`、`assembleWeightedFluxMatrix` 及相应边界阶段，
不会覆盖参数和数学含义不同的普通阶段。

加权对的第一行是 $A^*=-c a^{-1}\partial_x(a\,\cdot)$，第二行是
$A=c a\partial_x(\,\cdot/a)$；不等同普通 pair 的两个正导数块。
常数 $c=1,a=2$ 时对应 $G_{12}=-D_{12}$、$G_{21}=D_{21}$、
$G_{11}=-D_{11}/4$，后者来自双侧的 $1/a$ 跳跃罚项。
对正 $c$、相应齐次/周期边界，该跳跃块在物理质量内积中非负。
这套规范在 compiled 和 recipe 两种表示中保留，不能用同号普通算子替代。

`EllipticAssembly` 组合实际 `Pair`，不再继承返回算子对的类。它的
`assembleMatrix` / `assembleVector` 只返回消元后的扩散矩阵及载荷；派生类可以
覆写 `assembleOperatorPair`、`condensePair`、`assembleBoundaryPair`、
`condenseBoundaryPair`。默认 pair 及显式注入的实际 pair 都走同一调用路径。
运行中改变借入 pair 的边界/罚项会使本次消元失败，不发布失配缓存。

微分形式必须显式区别：

$$
D_{21}^{(r)}u\approx\partial_j(A_{rj}u)\quad\text{(conservative)},\qquad
D_{21}^{(r)}u\approx A_{rj}|_K\partial_j u\quad\text{(advective)}.
$$

普通 pair 默认 `differentialForm="conservative"`：界面外侧使用邻单元自己的系数。
消元扩散默认 `"advective"`：每个单元两侧迹都使用本单元系数，仅支持显式常数/分片常数页。
需要原逐单元 `A_K*grad(u)` 语义的 pair 消费者应显式选择 `"advective"`；
需要原 recipe 的 `div(A*u)` 语义则选择 `"conservative"`。以前两种表示对跳跃系数
采用不同公式，现在数学形式由选项决定。均匀系数下两者一致；不能据此将跳跃情形混用。
回调系数目前只声明 conservative 形式，未提供系数导数的 advective 回调明确拒绝。

## 变分方法的空间缓存身份

`PrimalPoissonSolver`、`BiharmonicSolver`、`MixedPoissonSolver` 和
`CurlCurlSolver` 的基类拥有装配缓存及最终提交。派生方法通过受保护的
`spatialParameters()` 返回一个普通值 struct，声明其附加的空间数学参数；
诊断计数和本次载荷不属于该记录。例如改变扩散系数的派生方法，应同时在
`createStiffnessForm()` 中使用该系数，并在 `spatialParameters()` 中声明它。

缓存键只含 `Space.Identity`、实际 `Element.algorithmIdentity()` 和此参数记录，
不在每次求解时复制完整网格或序列化空间。操作间的参数变化使矩阵及相关线性
工作缓存失效。一次操作内身份变化则抛出
`mdemat:application:SpatialParametersChanged`，不发布候选解，并移除已失配的
空间缓存。装配阶段返回的矩阵也必须满足相应有限维空间的轴和有限值约束。

构造参数保持固定；函数句柄闭包的外部可变数据不参与可推断的身份。改变这类
外部数据后必须先调用 `reset()`。已有的源项、边界值及约束仍是每次 `solve`
的输入，变化这些输入不会无故重新装配固定空间算子。

热方程的 `HeatSolver` 使用同一合同，成对提交质量矩阵和刚度矩阵。空间身份
改变时也会移除旧约化质量矩阵、刚度矩阵和约束映射；时间推进的接受态、历史及
每次求解的边界数据继续由实际 ODE 方法管理。永久测试
`TestSpatialCacheIdentity` 通过系数缩放、跨操作复用和操作中篡改验证这些边界，
而不是以装配次数减少代替数值正确性验证。

加权伴随对的稳定化采用 `jump(u/a)`。因此 Dirichlet 罚项的实际边界积分为
$c\tau\,\overline{v/a}\,(g/a)$，试函数及边界数据都带一个 $1/a$ 因子。
compiled 和 recipe 两条边界装配路径现与各自 `G11` 的 $1/a^2$ 归一化一致；
$A$ 的交叉通量载荷不受此修复影响。`TestWeightedBoundaryGauge` 使用常数和
变权重的独立物理端点积分、非零边界 patch、普通物理质量下的伴随关系及
$c>0$ 的正跳跃能量验收。它不把连续 $A/A^*$ 的规范尺度不变性误认为罚项
也必须尺度不变，亦不修改原有符号和秩/误差容差。
