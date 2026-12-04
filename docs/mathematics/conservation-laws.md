# 一般双曲守恒律与 DG 实现

本模块处理实状态 $u\in\mathbb R^m$、一至三维仿射网格上的平衡律

$$
\partial_t u+\sum_{j=1}^{d}\partial_{x_j}F_j(x,t,u)=S(x,t,u).
$$

它与常速线性输运是不同的问题族。原 `AdvectionSolver`、Upwind/SLDG 方法及其数据格式继续保留；非线性通量不伪装为常速矩阵。完整应用由 `application.hyperbolic.ConservationLawSolver` 组合 `custom.dg.ConservationLawAssembly`、具体数值通量和 `common.ode` 的实际时间方法。

## 数组和函数合同

空间使用标量 L2 基函数，系统分量是独立系数列，不是 H(div)/H(curl) 的内禀向量基。

| 数据 | 布局与接口 |
|---|---|
| 全局系数 | `C: ng × m` |
| 物理坐标／点状态 | `X: d × nq`；`U: m × nq` |
| 物理通量 | `Flux(X,t,U): m × d × nq`；一维也显式保留方向轴 |
| 源 | `Source(X,t,U): m × nq`，或 `m × 1` 常量；空值表示零源 |
| 特征速度界 | `WaveSpeed(X,t,UL,UR,n): 1 × nq`，有限、实、非负 |
| 外部 Riemann 状态 | `BoundaryState(X,t,Uminus,n): m × nq` |

通量和源在每个真实 trial state 上重新求值。状态、通量和特征界均检查轴、实数和有限性。合法 numeric 初值、源、外部状态、通量和特征界在输入边界转换为 double，避免整数乘除带来的饱和或矩阵运算错误。`WaveSpeed` 必须是法向特征速度的上界，不能用 $|F|$ 代替。对于一般非凸通量或系统，端点特征值未必给出所需的全区间界，模型提供者必须选择合法估计。

初值是物理分量 `m × nq` 或常量 `m × 1`。应用投影明确将系统分量转换为标量 FE 的独立场：常量为 `1 × m`，native recipe 样本为 `1 × nq × 1 × m`。两套已有 FE 表示分别经过其真实拟合/dual 阶段。

## 体积分、面通量和质量逆

令 $u_h|_K=\sum_a C_{K,a}\phi_{K,a}$。弱残差为

$$
M_K\dot C_K=R_K(C,t),\qquad
(M_K)_{ia}=\int_K\overline{\phi_i}\phi_a,
$$

$$
(R_K)_i=
\sum_j\int_K\overline{\partial_j\phi_i}\,F_j(x,t,u_h)
+\int_K\overline{\phi_i}\,S(x,t,u_h)
-\int_{\partial K}\overline{\phi_i}\,\widehat F.
$$

`prepareCell`、`tabulateVolume` 和 `factorMass` 构造真实物理表及局部正定质量因子。`assembleVolumeResidual` 对应前两项；`evaluateNumericalFlux` 对应面项；`applyMassInverse` 返回 $M_K^{-1}R_K$。因此公共 `residual(C,t,problem)` 是与输入同形的系数时间导数，时间层不再重复施加空间质量。

准备数据属于该组件的数值快照。轻量身份绑定不可变 `Space.Identity`、Element 的数学参数、数值通量身份、装配算法参数及可变周期配对。两次调用之间修改已声明参数会自动重建准备表；准备、残差或 CFL 求值中途修改则清理缓存并报错，不返回混合定义的结果。准备完成后才提交整套缓存；失败不会发布半套数据。公开残差、CFL 求值与准备禁止重入。默认求积度为 $3p+2$，覆盖仿射多项式空间中 Burgers 的三次弱乘积；这不是任意非多项式通量的精确积分声明。

没有构造大小为 $(ng\,m)^2$ 的全局块矩阵。分量共享标量局部质量因子。准备数组和 RHS 工作区使用明确的数值存储预算，预算不是 MATLAB 分配器或进程峰值。

## Rusanov 方法族与局部守恒

`NumericalFlux` 定义稳定的法向通量合同；具体 `RusanovFlux` 使用

$$
\widehat F(U_L,U_R;n)=
\frac{F(U_L)\cdot n+F(U_R)\cdot n}{2}
-\frac{\alpha}{2}(U_R-U_L).
$$

`centralFlux` 和 `dissipation` 是可覆写的实际数学阶段。该通量满足一致性与成对守恒性：

$$
\widehat F(U,U;n)=F(U)\cdot n,\qquad
\widehat F(U_R,U_L;-n)=-\widehat F(U_L,U_R;n).
$$

每个 canonical facet 只计算一次数值通量，随后以左侧负、右侧正的弱载荷散射。平移周期面的两端作为同一配对处理，不对每个单元重新评估一套可能不同的数值面通量。右侧基函数在同一物理迹点或其周期平移点求值。

对于包含常数的 DG 多项式空间，单元常数检验给出

$$
\frac{d}{dt}\int_Ku_h=
\int_K S-\int_{\partial K}\widehat F.
$$

内部面和周期面相消，故总体各分量质量的变化仅来自物理边界与源。`residual` 的可选报告分别给出 `ComponentMassRate`、`SourceIntegral`、`OutwardBoundaryFlux` 和它们的守恒缺陷。空间变系数通量未必使常量状态静止；不能把总体守恒混同于任意 $x$ 依赖通量的 free-stream 保持。

周期模式要求物理数据周期匹配；非结构单纯形网格需显式周期配对。`outflow` 取 $U^+=U^-$；`exterior` 由模型提供外部 Riemann 状态，可用于入流或壁面特化。它不是对所有系统分量强加本质 Dirichlet 条件。间断空间系数的专用界面 Riemann 模型仍需单独设计。

## 时间推进、CFL 与恢复

实际 ODE 方法负责 RK/BDF 阶段、接受态、缓存和必要历史。应用使用现有 `common.execution.evolve`：固定步长为 `fixed-anchored`；给出 `cfl` 时为 `owner`，每个接受态调用 `suggestStep` 并以显式 `dt` 作上限：

$$
\Delta t\ \leq\mathrm{CFL}\min_K
\frac{|K|}{(2p+1)\sum_{e\subset\partial K}|e|\max_q\alpha_e(q)}.
$$

这是几何分辨率策略，不是对所有高阶空间、源或时间方法的稳定性证明。不能仅由初值计算一次非线性速度并宣称全程 CFL 有效。时间循环不重复实现 RK；`initialize`／`advance` 是真实积分器，驱动通过 delegated clock 检查同一个接受时钟。

恢复使用显式 continuation、实际时间方法身份、通量类/参数、空间描述与用户 `modelIdentity`。闭包文本不能可靠识别捕获的物理参数，因此从初次计算起就应声明非空模型身份，恢复与 checkpoint 才被允许。方法缓存和图形对象不写入数值 continuation。求解整体绑定应用、装配、通量、Element 和实际时间方法的数学身份；在 RHS 返回前、真实时间推进前后及最终发布前检查。trial 中的变更在积分器提交前拒绝；观察回调发生在合法接受之后，其变更不允许继续推进或发布最终解。失败不会发布无效解；重复求解重置时间方法的数值记忆。

## 验证、使用和范围

`TestConservationLawFlux` 验证一致性、侧交换和系统轴。`TestConservationLawAssembly` 使用独立非均匀有限体积公式验证 P0 Burgers、原 Upwind 矩阵验证线性特例，并核对一至三维双网格及源/边界预算。非均匀初值测试必须在真实网格节点处定义跳跃；最近 cell-center 插值会移动物理间断，早期无效 fixture 的失败与修正原因单独保留。

`TestConservationLawApplications` 验证耦合系统的源和外部边界、平滑 Burgers／系统收敛，以及 P0 激波的 Rankine--Hugoniot 速度、质量、范围与熵输入界。没有声明无 limiter 的高阶 DG 在激波上单调或正性保持，也没有把通用回调能力冒充完整 Euler 专用求解器。

源码示例：

```matlab
mesh = mdemat.common.geometry.boxMesh([0,1],16,periodic=true);
space = mdemat.common.fem.Space(mesh,mdemat.common.fem.modalElement("interval",1));
problem = mdemat.application.hyperbolic.conservationLawProblem( ...
    @(X,t,U)reshape(U.^2/2,1,1,[]), ...
    @(X,t,L,R,n)max(abs(L),abs(R)), @(X).8+.15*sin(2*pi*X));
solver = mdemat.application.hyperbolic.ConservationLawSolver(space);
[solution,report] = solver.solve(problem,[0,.03],dt=.005,cfl=.2);
```

为 `toolbox/examples/hyperbolic` 添加路径后，直接运行
[burgersExample](../../toolbox/examples/hyperbolic/burgersExample.m) 或
[coupledConservationExample](../../toolbox/examples/hyperbolic/coupledConservationExample.m)。
它们分别定义标量 Burgers 和固定二乘二线性系统，内部复用私有构造代码；不存在另一个公开的通用守恒律算例选择器。
自定义通量仍使用 application 的 `conservationLawProblem` 与求解器 API。
`plot=true` 每个分量独占 Figure，并显示实际网格；已有图元按帧更新。
`Tables.Accuracy` 保存物理误差，非空 `outputDirectory` 才导出 CSV、MAT 和 manifest。
[manufacturedBurgersStudy](../../toolbox/examples/hyperbolic/manufacturedBurgersStudy.m)
专门组织强迫 Burgers 制造解的空间、时间、联合、边界与计时研究，不把单次传播误差当作收敛阶证明。

光滑 Burgers 初值为 $u_0(x)=0.8+0.15\sin(2\pi x)$，参考解通过特征脚 $\xi+t u_0(\xi)=x$ 求得。仅在 $t<1/(0.3\pi)$ 使用；此时特征映射严格单调，且 $\xi\in[x-0.95t,x-0.65t]$。指南在该区间二分至浮点端点停滞或 64 次收缩，保留周期相位，不再依赖固定次数的无保护 Newton。`TestConservationLawGuide` 在首次成激波时间的 99% 处，用独立括区间 `fzero` 重算两种网格的物理误差三范数；该检验只验证参考解及误差表，不把粗网格 P0 解称作高精度解。
