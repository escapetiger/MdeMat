# 双重守恒的非线性势扩散

本模块实现 Yu 等提出的 modified DoC-LDG，而不是将普通 LDG 的质量守恒和扩散耗散改称“双重守恒”。依据为 [作者稿 §2.3.5、附录 B.1](https://bpb-us-w2.wpmucdn.com/sites.brown.edu/dist/0/348/files/2025/05/paper5.5.25.pdf)，正式论文 DOI：[10.1090/mcom/4167](https://doi.org/10.1090/mcom/4167)。仓库 `docs/references/` 保留参考文献；论文不属于 toolbox 发布载荷。

当前算法范围为：一维周期区间、仿射非均匀 `Grid` 或任意单元顺序的 interval `Triangulation`、实标量完整多项式 L2 空间，次数 $p\ge1$。实际空间至少包含常数与物理坐标函数，并对物理求导闭合；准备时通过实际表与质量投影检查，以保留能量论证中 $w=u_x$ 的合法性。辅助量、原变量共用现有 `Space`；不创建第二套网格或自由度编号。二维的逐坐标交替选迹需要另行实现，当前接口明确拒绝多维、协调空间和 $p=0$。

## 模型及局部弱形式

模型是

$$
u_t+\partial_xf(x,t,u)=\partial_{xx}A(u)+S(x,t,u),\qquad
a(u)=A'(u)\ge0.\tag{D1}
$$

`potentialDiffusionProblem(Potential,Derivative,Initial,diffusivityBound=B,...)` 保存数学回调、物理初值及有限非负导数上界 $B$。`Potential(u)` 和 `Derivative(u)` 接收并返回同形实行向量。`Source(X,t,u)` 返回同形样本，实标量源允许广播。`Secant(uL,uR)` 是可选解析割线。`A` 只依赖于 $u$：将 $A(x)u$ 填入这里会得到另一条方程，变系数线性扩散应使用 `reactionDiffusionProblem`。

定义 $q=\partial_xA(u)$。每个单元 $K=(x_L,x_R)$，对 $w,v\in V_h|_K$：

$$
(q_h,w)_K=-(A(u_h),w_x)_K
+\widehat A_Rw_R-\widehat A_Lw_L,\tag{D2}
$$

$$
(\dot u_h,v)_K=-(q_h-f(u_h),v_x)_K
+(\widehat q_R-\widehat f_R)v_R-(\widehat q_L-\widehat f_L)v_L+(S,v)_K.\tag{D3}
$$

上式中的内积均为物理测度。代码先累加弱载荷，再使用实际单元质量矩阵的 Cholesky 分解求解；`residual` 已是 $\dot U$，不得再施加质量逆。每个物理面按从左到右唯一编号，周期平移面也只处理一次；同一通量对相邻单元反号散射，因此单元存储顺序不影响守恒。

## 真实 DoC 数值通量与惩罚

令 $[z]=z^+-z^-$，左右迹指物理方向，不指单元数组顺序。采用

$$
\widehat A=A(u^-),\qquad
\widehat q=2q^+-d_A(u^-,u^+)\,u_x^++\tau_e[u],\tag{D4}
$$

$$
d_A(l,r)=\begin{cases}\dfrac{A(r)-A(l)}{r-l},&r\ne l,\\A'(l),&r=l.\end{cases}\tag{D5}
$$

这就是论文式 (2.27)。`2*qplus-slope*gradient` 不能删成 `qplus`：后者为 LDG-P，其退化扩散稳定性条件与本方法不同。非线性割线不能用任意一侧 $A'$ 代替。例如 $A(u)=u^3$ 的解析割线为 $l^2+lr+r^2$。

默认浮点割线对相邻、相差不超过 32 ULP 的迹取连续导数极限，避免不可分辨的势函数相减；这只处理机器精度附近的商，不截断原变量或势跳量。有解析公式时应传入 `secant`。所有体积和面迹处的导数取值，以及面割线，都必须处于 $[0,B]$，否则明确报错。回调采样检查不能证明任意函数在整个实轴满足界；上界由模型给出，并须覆盖所有实际计算状态，包括多项式的非节点取值。

较大状态差仍可能出现势值消去，例如 $A(u)=0.1u$、$l=1,r=1.0003$。默认路径以 $8(\operatorname{eps}|A(l)|+\operatorname{eps}|A(r)|)$ 为势值舍入包络，并传播差分、除法的舍入尺度。只有越界幅度可由该包络解释，或商的相对舍入不确定性已超过 $\sqrt{\epsilon}$，才使用恒等式

$$
d_A(l,r)=\int_0^1 A'((1-\theta)l+\theta r)\,d\theta
$$

的三点正权 Gauss 均值稳定恢复。每个导数样本仍经过原来的 $[0,B]$ 检查；恢复均值也须与原商的舍入包络相容，否则拒绝，而不是默许不一致的 `Potential/Derivative`。对可分辨的真正违约仍报错。解析割线不走此恢复路径，也不放宽原来的界。该舍入准则是针对浮点势值的局部判断，不是对任意用户回调内部运算误差的全域认证；非多项式导数均值也仍有求积误差，不能可靠恢复时应提供一致的解析割线。这里不裁剪原变量、势值或差商。

对面 $e$ 两侧实际质量矩阵 $M_\pm$ 和端点基向量 $b_\pm$，准备阶段计算

$$
C_e=\max\{b_-^TM_-^{-1}b_-,\ b_+^TM_+^{-1}b_+\},\qquad
\tau_e=\eta B C_e,\quad \eta\ge3.\tag{D6}
$$

默认 $\eta=4$。完整 $P_p$ 在长度 $h$ 的区间上端点逆迹常数为 $(p+1)^2/h$；实际质量表达式使其适用于换基、非均匀物理单元，而非假定参考归一化。均匀网格上对应附录 B.1 的 $\sigma/h\ge3\mu B/h$，非均匀网格逐面取相邻逆迹上界。该估计不要求 $\min a>0$，$B=0$ 时扩散和惩罚均为零。

## “双重守恒”的含义

取连续、周期的物理 P1 顶点帽函数 $\psi_j$。因 $p\ge1$，其单元限制属于测试空间，且每个单元的 $\psi'_j$ 为常数。将 (D3) 中的扩散项求和，$\widehat q$ 因帽函数连续而相消；再用 (D2) 的 $w=\psi'_j$ 得到

$$
\frac{d}{dt}\int_\Omega u_h\psi_j\,dx
=-\sum_K\psi'_{j,K}(\widehat A_{K,R}-\widehat A_{K,L})
+\mathcal C_j+\int_\Omega S\psi_j\,dx.\tag{D7}
$$

$\mathcal C_j$ 是对应对流弱项，纯扩散时为零。这是离散双重分部求和/对偶帽函数矩恒等式，给出论文的局部双重平均守恒结构，并非第二个独立全局守恒量。$\sum_j\psi_j=1$ 同时恢复周期质量平衡：

$$
\frac{d}{dt}\int_\Omega u_h\,dx=\int_\Omega S\,dx.\tag{D8}
$$

扩散另满足适当惩罚下的**半离散** L2 耗散

$$
\frac{d}{dt}\frac12\|u_h\|_{L^2}^2\le0\quad(f=S=0).\tag{D9}
$$

不声称 L2 能量守恒，也不将 (D8)+(D9) 作为 DoC 的定义。数值积分须足够准确；默认体积精确次数为 $4p+4$，覆盖立方势的多项式积分。任意非多项式势的积分误差需要单独评估，不能仅因默认求积就宣称继承连续积分下的全部稳定性定理。

## 代码组分与可继承真实阶段

| 公式/职责 | `DoublyConservativeLdgAssembly` 的真实阶段 |
| --- | --- |
| 物理表、质量分解、周期面、(D6) | `prepareGeometry` |
| 体积 $u_h,A(u_h)$ | `volumePotential`、`evaluatePotential`、`evaluateDerivative` |
| (D4) 中 $\widehat A$ | `potentialFlux` |
| (D5) | `dividedDifference` |
| (D4) 中 $\widehat q$ | `diffusionFlux` |
| (D2) | `recoverAuxiliary`、`solveMass` |
| (D3) | `assembleResidual`、`sourceValues` |

公共 `prepare/residual/auxiliary` 维护缓存身份、重入保护、输出形状及有限性。派生方法可覆盖实际数学阶段；可变数学参数必须由 `spatialParameters` 声明，计数器不进入身份。中途改变数学参数会失效缓存并报错。几何缓存只存有限元表和局部质量/面数据，不缓存模型回调、源或 trial $q$；`maxBytes` 约束准备数组估计，不冒充整个 MATLAB 进程的内存硬上限。

`[R,details]=assembly.residual(U,t,problem)` 的 `details` 只描述**当前 trial**：局部辅助系数、质量、能量及其率、两种数值通量。单输出路径避免仅为诊断重复求解扩散质量系统。`assembly.auxiliary(U,problem)` 单独恢复辅助场，不评估源和对流。

## 完整求解与使用

```matlab
mesh = mdemat.data.mesh.Grid({[0,.1,.3,.6,1]});
element = mdemat.common.fem.lagrangeElement("interval",1,conformity="L2");
space = mdemat.common.fem.Space(mesh,element);
model = mdemat.application.parabolic.potentialDiffusionProblem( ...
    @(u)u.^3,@(u)3*u.^2,@(X)1+.1*sin(2*pi*X), ...
    diffusivityBound=8,secant=@(a,b)a.^2+a.*b+b.^2);
solver = mdemat.application.parabolic.DoublyConservativeDiffusionSolver(space);
[solution,report,continuation] = solver.solve(model,[0,.001],dt=1e-6, ...
    modelIdentity=struct('Potential','u^3','Source',0,'Initial','1+0.1*sin(2*pi*x)'));
```

初值默认通过物理 L2 投影构造；不是将 nodal 插值和 L2 投影混同。显式给定系数使用 `initialCoefficients`。`Triangulation` 的两个周期端点应显式调用 `matchPeriodicFaces` 和 `setPeriodicity` 配对。

`DoublyConservativeDiffusionSolver` 默认组合实际 `Ssprk3Integrator`，也接受其他普通 ODE 方法；时间推进、接受态、历史和 continuation 由原有 ODE owner 维护。应用真实阶段为 `projectInitial/createConvectionAssembly/createOdeProblem/reconstructAuxiliary`。trial 辅助场不公开为接受态；返回的 `AuxiliaryCoefficients` 仅从最终**实际接受时间**和系数重构，提前停止同样成立。报告的质量变化以本次继续积分片段的初始接受态为基准。

continuation/checkpoint 绑定可移植的 `describeSpace` 数学记录、实际装配类及 `algorithmIdentity`（惩罚、求积和派生数学参数）、应用派生参数、可选对流通量方法以及导数上界/常量源。相同几何和实际元的另一 `Space` 实例可恢复，不能将等长系数误解释到不同网格、换基或惩罚方法上。`modelIdentity` 必须在首次运行就声明稳定、非空的普通值记录，恢复和 `checkpoint` 沿用该记录；势函数/源/对流的回调及捕获状态由用户的模型记录描述，框架不把 `func2str` 当成闭包数学身份的证明。

可选 `convection=conservationLawProblem(...)` 必须是标量周期且不含独立源。应用组合现有 `ConservationLawAssembly` 的质量归一化对流残差；源仅在 DoC 残差计入一次。对流通量可随 $x,t$ 变化，扩散势仍只依赖于 $u$。不因为组合了 Rusanov 就宣称高阶全离散正性或熵稳定。

显式扩散步长通常随 $h_{\min}^2/[B(p+1)^4]$ 缩小；指南的安全系数针对展示参数，不能代替通用非线性 CFL 证明。无自动正性裁剪；改动高阶多项式会改变 (D7) 的数学合同，应作为独立方法研究。

为 `examples/parabolic` 添加路径后，两个具体实验分别是
[heatConservationStudy](../../toolbox/examples/parabolic/heatConservationStudy.m)
（线性热方程的质量守恒检验）和
[porousMediumExample](../../toolbox/examples/parabolic/porousMediumExample.m)
（\(u_t=(u^3)_{xx}\) 的 Barenblatt 解）。
两者内部复用私有求解代码，不再通过公开 `caseName` 在不同方程之间切换。
`meshType="structured"` 与 `"unstructured"` 使用同一组非均匀物理节点，改变网格组织。
`Tables.Accuracy` 保留物理误差和质量变化；`plot=true` 每场独占 Figure 并显示网格。
只有非空 `outputDirectory` 才导出结果。它们没有凭空增加通用时间阶或边界研究能力，
具体范围以各入口的具名 options 和返回报告为准。

指南使用的 recipe Lagrange 元当前支持 `degree=1:4`；这不限制 DoC 核心通过其他完整多项式表示使用更高次数。PME 指南在周期区间 $[-5,5]$ 上以整线 Barenblatt 解作为参考，适用条件为支撑尚未触边：$\sqrt{12}(1+T)^{1/4}<5$，即 $0<T<625/144-1\approx3.34028$。默认和回归中的 $T=0.01$ 满足此条件。指南在构网和积分前拒绝触边及越界时间；研究更长时间时应更换周期参考解或扩大计算区域，不能沿用这张精确解误差表。

## 验证合同

- `TestDoublyConservativeLdg`：独立闭式 P1 物理质量/帽函数矩计算验证 (D7)，非均匀 Grid 和重排 interval Triangulation；逐面解析立方割线验证 (D4)，与普通 LDG-P 明确区分；P2 的 recipe nodal/modal 与 compiled nodal/modal 的物理换基一致性；退化/零扩散能量率、源质量、近浮点迹、真实派生阶段、重入/预算/错误空间。
- `TestPotentialDiffusionSolver`：源每 trial 单元只求一次，最终接受辅助重构不重复源；时间历史和 continuation 的实际接受态；独立同构空间可恢复，不同物理网格、惩罚或派生数学参数拒绝旧记录；对流组合不重复源；派生应用阶段及失败后重用。
- `TestDoublyConservativeDiffusion`：线性势采用独立生成矩阵与 `expm` 排除时间误差，物理 L2 网格收敛；$A(u)=u^3$ 的普通 ODE 实际求解与 Barenblatt 弱解比较，在三层网格上检查 L1 误差递减、质量和安全步长下的能量下降。采用 $u=t^{-1/4}(1-x^2/(12\sqrt t))_+^{1/2}$，初始物理时刻为 1，计算域 $[-5,5]$ 覆盖有限传播支撑；不把短时间研究说成论文全部长时间结果的复现。
- `TestDoCDiffusionGuide`：两种网格、物理误差、显式表导出恢复、默认无副作用、单 Figure 和真实网格覆盖。

验证结果以当前源码的实际原生 MATLAB 运行证据为准；本页描述数学与测试合同，不以尚未运行的测试宣称验收通过。
