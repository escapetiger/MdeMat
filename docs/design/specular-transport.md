# Cartesian 盒域上的镜面反射输运

本设计实现一至三维 `data.mesh.Grid` 上的离散速度输运，支持均匀和显式非均匀轴。反射由边界处的速度分支交换和真实特征路径定义；版本保持 `1.0.0`。生产模块使用普通数值数组、轻量问题记录及具体方法对象，区间运算和速度配对保持为简单函数。

## 数学问题与速度闭合

在盒域 \(\Omega=\prod_{a=1}^d[\ell_a,\ell_a+L_a]\) 上，令

\[
\partial_t f_r+v_r\cdot\nabla_x f_r=0,
\qquad r=1,\ldots,n_v.
\tag{R1}
\]

边界外法向为 \(n\)，镜面反射矩阵为 \(R_n=I-2nn^T\)。对入流方向 \(v_r\cdot n<0\)，边界条件为

\[
f_r(x,t)=f_s(x,t),\qquad v_s=R_n v_r.
\tag{R2}
\]

固定单速度标量问题只有一个传播方向，通常没有 R2 所需的反向速度分量。因此本模型由显式的 `specularTransportProblem` 构造，既有 `advectionProblem` 继续表达原来的单速度标量问题。特别是旧输入 `[1,2]` 表示二维单速度，不能静默改解释为一维的两个离散速度。

本轮边界法向为坐标轴方向。用

\[
V=[v_1,\ldots,v_{n_v}]\in\mathbb R^{d\times n_v},\quad
R_a=I-2e_ae_a^T,\quad
v_{P_a(r)}=R_av_r
\tag{R3}
\]

定义各轴速度排列。输入必须满足：

- 速度列有限、互异，并对每一个坐标轴的符号翻转精确闭合。
- \(P_a^2=I\)，且 \(P_aP_b=P_bP_a\)。零法向速度在该轴反射下保持自身。
- 速度测度 \(w_r\) 有限且严格为正，并满足 \(w_{P_a(r)}=w_r\)。权重不要求总和为一。

这些合同由 [reflectionPartners](../../toolbox/+mdemat/+common/+geometry/reflectionPartners.m) 验证，返回 `nv-by-d` 的 partner 表。坐标和权重按 double 值解释。Cartesian 符号翻转在二进制浮点数上是精确运算，因此配对采用精确相等；近对称数据不会被隐式合并、取平均或修正。否则对向速度的微小差异可能随长时间飞行放大，破坏期望的闭合反射流。需要对称求积时，应先显式构造符号轨道及其相同权重。

可包含多个不同速度模长的闭合轨道，以及一个静止方向。仅取二维向量 \(v\) 和 \(-v\) 通常不能满足 R3：一面墙只翻转法向分量，保留切向分量。

## 相空间离散与数组布局

空间仍使用一个标量 L2 有限元空间，每个速度对应一列独立系数：

\[
f_h(x,v_r)=\sum_{i=1}^{n_g}U_{ir}\phi_i(x),
\qquad U\in\mathbb C^{n_g\times n_v}.
\tag{R4}
\]

公开初值回调为 `Initial(X)`，返回 `velocity-by-point`；数值常量为 `nv-by-1`。完整求解器把它投影成 `ng-by-nv`，并处理原生 finite-element recipe 的独立 field 轴。速度分支不是有限元的内在向量分量，不需要建立第二套空间或向量元。
初值通过真实 protected `AdvectionSolver.projectSpecularInitial` 阶段执行物理 L2 投影，
复用 `common.fem.projectField` 的质量与载荷算法。Hermite/BFS 等物理导数 dual 的系数
由投影求得，用户只提供函数值；不会伪造零导数，也不把 canonical interpolation 当作 L2 投影。
旧单速度模型继续使用原 `projectInitial` 阶段。所有初态在进入装配和时间推进前独立验证其有限性及 `ng-by-nv` 形状。
应用的系数工作态保持稠密 `ng-by-nv` 数组，使原生单元的 cell／field 多维重构和时间阶段
使用一致布局；投影在入口完成这一存储规范化，联合传输和迎风矩阵继续保持稀疏。

联合转移作用于 MATLAB 的 `U(:)`：

\[
\operatorname{jointDof}(i,r)=i+(r-1)n_g.
\tag{R5}
\]

同一个速度中的空间自由度连续；空间内部保留原来的单元与局部 DOF 顺序。`common.dae.structured.integrateLinear` 已支持这个矩阵初值并保存 `CoefficientShape=[ng,nv]`，历史每列则是一次接受状态的完整 `U(:)`。

## 半拉格朗日镜像弱转移

设目标、历史时刻分别为 \(t_+,t_-\)，有符号时间差及目标速度位移为

\[
\Delta t=t_+-t_-,\qquad \delta_r=v_r\Delta t.
\tag{R6}
\]

使用域内坐标 \(z=x-\ell\)。令 \(R=\operatorname{diag}(\sigma_1,\ldots,\sigma_d)\)，\(\sigma_a\in\{-1,1\}\)，以及整数向量 \(m\)。历史源单元 \(J_0=J-\ell\) 的展开镜像为 \(RJ_0+2m\odot L\)。与目标单元 \(K_0\) 的交叠是

\[
D_{KJ}^{R,m,r}=K_0\cap\bigl(RJ_0+2m\odot L+\delta_r\bigr).
\tag{R7}
\]

在此片段中，历史位置和速度分支分别为

\[
x_-=\ell+R\bigl(z-\delta_r-2m\odot L\bigr),
\qquad v_s=Rv_r.
\tag{R8}
\]

局部物理质量及联合转移块定义为

\[
\begin{aligned}
(M_K)_{ij}&=\int_K\overline{\phi_{K,i}(x)}\phi_{K,j}(x)\,dx,\\
M_K T_{(K,r),(J,s)}
&=\sum_{\substack{R,m\\v_s=Rv_r}}
\int_{D_{KJ}^{R,m,r}}
\overline{\phi_K(\ell+z)}\,
\phi_J\!\left(\ell+R(z-\delta_r-2m\odot L)\right)^T dz.
\end{aligned}
\tag{R9}
\]

仅正测度交叠产生矩阵块。反射保持体积，\(|\det R|=1\)，无需额外的体积缩放。闭合模型没有外部入流载荷，更新是 `Uplus(:)=T*Uminus(:)`。

实现位于 [SemiLagrangianAssembly](../../toolbox/+mdemat/+custom/+sldg/SemiLagrangianAssembly.m) 的 protected `assembleReflectingMatrix`，以及 [cartesianTransfer](../../toolbox/+mdemat/+custom/+sldg/private/cartesianTransfer.m)。它沿用各轴有序区间扫描：正常镜像按原源序扫描，反射镜像按反向源序扫描，再组合实际矩形交叠。每片使用足够阶数的张量 Gauss 积分，不跨越上游 DG 跳跃采样。

对交叠点的源参考坐标，代码使用

\[
\widehat\xi_J
=\widehat c+J_J^{-1}\!\left(R(z-\mathrm{shift})-c_J\right),
\qquad \mathrm{shift}=\delta_r+2m\odot L,
\tag{R10}
\]

其中 \(c_J\) 是源单元的域内中心，\(\widehat c\) 是实际参考域中心。目标坐标独立使用 \(\widehat\xi_K=\widehat c+J_K^{-1}(z-c_K)\)。源、目标的 Jacobian 和宽度可能不同。实际物理基仍由 `Element.tabulateCell` 给出；Hermite 等物理导数 dual 的单位和符号不能通过简单交换速度列处理。质量通过 Cholesky 求解，每个单元在一次调用内只分解一次，供各速度分支复用。

### 长步长、半周期和角点

每轴反射流的周期是 \(2L_a\)。实现先用 `rem(delta,2L)` 保留正负微小位移，再双向中心化到 \((-L,L]\)。`-L` 和 `+L` 取相同代表，因此保留相同的半周期反射位置、速度与源分区。使用 `rem` 也避免小负位移经 `mod` 后接近 `2L` 的相消。

约化消去的是偶数次反射，速度分支的奇偶信息仍由镜像方向保留；不能按 \(L\) 取模。任意长步不需要逐次追踪每次撞墙。一次半周期在一维将位置变为 \(L-z\) 并交换速度；高阶空间还要反射参考坐标。整周期回到相同位置与速度。

多轴角点的反射排列相互交换，组合方向由各轴符号共同决定。零速度分量不产生额外方向；完全静止的速度保持原场。反向时间仍使用 R6 的同一个有符号公式。

域内坐标消除大物理平移引起的无谓消减。`Grid.uniform` 的间距继续来自已认证的 affine map，不用显示顶点的舍入差重新定义它。一般非均匀轴保留真实输入坐标。

### 与既有均匀质量协议的区别

反射矩阵在均匀、非均匀 Grid 上均返回 R9 的已归一化 \(T\)，零位移为 `speye(ng*nv)`。调用方不再额外除空间质量。

原单速度均匀 compiled 平移路径仍返回参考 overlap moments，零位移为参考 Gram。`transferEquation` 从同一实现的 `transfer(t,t)` 取得左端质量，维持各路径自身一致的两时刻协议；该记录不应解释成普通的时变质量方程 \(M(t)\dot U=0\)。原非反射合同和已有时间推进族不因新边界而被替换。

## 迎风 DG 的反射边界块

迎风离散先保留各速度的原体积分、内部面通量和齐次入流算子。在边界面 \(F\subset\partial K\)，令 \(q_r=v_r\cdot n_F<0\)，\(s=P_a(r)\)。所需的反射入流是同一位置、同一边界单元中的出流分支，于是添加

\[
A_{(K,r),(K,s)}^{F}
=q_r M_K^{-1}\int_F\overline{\phi_K}\,\phi_K^T\,dS.
\tag{R11}
\]

这是散度算子 \(A\) 的块，完整求解器的时间生成元为 **\(-A\)**。面系数 \(q_r\) 为负；它在生成元中提供正确的入流增益。配对权重相等、法向速度相反，使总壁面质量通量抵消。各速度原有出流通量继续保留。

实际阶段为 [UpwindAssembly](../../toolbox/+mdemat/+custom/+dg/UpwindAssembly.m) 的 `assembleReflectingMatrix` 与 `assembleReflectingBoundary`；物理壁面矩阵位于 [reflectingBoundaryMatrix](../../toolbox/+mdemat/+custom/+dg/private/reflectingBoundaryMatrix.m)。[UpwindAdvectionSolver](../../toolbox/+mdemat/+application/+hyperbolic/UpwindAdvectionSolver.m) 组合 `linear=-assembly.assembleMatrix(V)`。公开 reflecting 模式明确表示速度族，避免将 `d-by-nv` 误读为旧标量接口中的逐单元 `d-by-ne` 速度页。

半离散的守恒与耗散性质不自动保证任意时间方法、任意步长稳定。迎风方法仍需按实际时间积分器和网格尺度控制步长。

## 守恒、质量范数和反向时间

令 \(\lambda_i=\int_\Omega\phi_i\)，则物理总质量和质量矩阵为

\[
\mathfrak m(U)=\lambda^T U w,
\qquad \mathcal M=\operatorname{diag}(w)\otimes M_{\rm space}.
\tag{R12}
\]

这里积分是普通转置，质量内积使用共轭转置。每个速度分支的质量可以因墙面交换而变化，守恒对象是 R12。若 \(c_1\) 是空间常函数的实际系数，规范化 SL 转移满足

\[
T(\mathbf1_{n_v}\otimes c_1)=\mathbf1_{n_v}\otimes c_1,
\quad (w\otimes\lambda)^T T=(w\otimes\lambda)^T,
\quad \|Tq\|_{\mathcal M}\le\|q\|_{\mathcal M}.
\tag{R13}
\]

空间投影通常会损失信息。反向转移的正确伴随关系是

\[
\mathcal M T(-\Delta t)=T(\Delta t)^*\mathcal M,
\tag{R14}
\]

而一般不要求 \(T(-\Delta t)T(\Delta t)=I\)。Hermite 常函数系数中的导数项为零；modal 系数也不等于所有分量全一。R13–R14 是单个弱转移的数学合同，完整多步、多阶段时间方法另按自己的递推验证。

## 求解器所有权、历史和 checkpoint

[AdvectionSolver](../../toolbox/+mdemat/+application/+hyperbolic/AdvectionSolver.m) 维护 `Space`、`Integrator`、`Method`、`Solution`、`Report` 和运行状态。接受前验证端点的 `ng-by-nv` 轴及有限值，并验证历史终列就是公开端点的 `U(:)`。实际数值推进继续由原 structured 积分器维护；观察和 GUI 接收接受态，不拥有另一份数值时间线。

反射解中的 `U`、`Time`、`Method`、`Velocity`、`VelocityWeights` 保留分支意义。报告的 `InitialMass`、`FinalMass`、`MassChange` 是速度加权总质量；`InitialComponentMass`、`FinalComponentMass`、`ComponentMassChange` 保存未加速度权重的各分支积分。`SegmentInitialMass` 和 `SegmentMassChange` 描述本次恢复后的实际积分段，区别于相对问题初值的全程变化。

`report.Time.Checkpoint` 使用 `mdemat.specularAdvectionCheckpoint` 普通记录，保存：

| 字段 | 数学意义 |
|---|---|
| `Method` | 公开空间离散方法标识 `sldg`／`uwdg` |
| `Velocity`、`VelocityWeights` | 原顺序的物理速度和测度 |
| `Space` | `describeSpace` 的有限元、网格、DOF 与实际元方法描述 |
| `Evolution` | 既有 completed-step 记录、系数形状、接受态及积分器历史 |

恢复前精确核对这些绑定，再由原积分器恢复完成步。裸 `Evolution` 不能代替反射模型的外层绑定。特殊派生算法的额外参数、初值回调和观察资源继续由调用方以相同数学定义重建，记录不执行任意保存的回调或构造器。

SL 装配的公共入口独立验证速度闭合、联合尺寸、有限候选和重入状态；失败恢复原 `VolumePieces` 与 `Status`。`VolumePieces` 仅描述最近一次成功装配，不是缓存有效性的证明。专用方法可以覆写真实的 protected 反射矩阵阶段；公共接受边界继续执行。迎风方法同样保留其体、面、反射壁面阶段与候选验证。

## 调用与问题算例

显式空间和速度族的完整调用：

```matlab
mesh = mdemat.data.mesh.Grid({[0,.04,.2,.55,1]});
space = mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(1,2));
initial = @(X) [1+.2*cos(-pi*X(1,:)+.3); ...
               1+.2*cos( pi*X(1,:)+.3)];
problem = mdemat.application.hyperbolic.specularTransportProblem( ...
    [-1,1],initial,weights=[.5;.5]);
[solution,report,history] = mdemat.application.hyperbolic.solveAdvection( ...
    problem,space,mdemat.common.dae.structured.BeIntegrator(1.3), ...
    method="sldg",dt=1.3,storeHistory=true);
report.MassChange
report.ComponentMassChange
```

同一问题可选择 `method="uwdg"`，并给出与实际时间积分器相容的步长。初值两行分别对应 `[-1,1]` 的原顺序，权重也逐方向给出，不自动广播单个 `.5`。

[reflectionTransportStudy](../../toolbox/examples/hyperbolic/reflectionTransportStudy.m) 是统一的反射问题入口，在同一数学配置中选择 `sldg`／`uwdg`：

```matlab
addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'examples','hyperbolic'));
r = reflectionTransportStudy(experiment="space",method="sldg", ...
    dimension=2,speed=[1,.7],meshGrading=[1.4,1.2], ...
    resolution=[3,3],degree=2,levels=3,finalTime=2.3);
r.Tables.Accuracy
r.Tables.Diagnostics

b = reflectionTransportStudy(experiment="benchmark",method="uwdg", ...
    resolution=16,degree=1,meshGrading=1.5,finalTime=.3,plot=true);
```

算例使用单位盒、正或零的逐轴 `speed` 构造所有不同符号分支，等权 `1/nv`。独立解析场是

\[
f_\sigma(x,t)=1+A\prod_{a=1}^d
\cos\!\left(\pi(\sigma_a x_a-c_at)+\theta_a\right).
\tag{R15}
\]

它直接满足输运方程与各壁面的镜面配对，不调用生产镜像搜索。误差逐速度计算后按测度汇总，避免相反方向的误差在总密度中相消。

`experiment="space"` 逐一平分原 Grid 区间，保留分级几何。自动 SLDG 采用一次后向 Euler 特征转移，去除 ODE 截断误差，仍保留初值与终态的空间投影误差。自动迎风 DG 使用 RK4，并从最细网格选一个所有层共用的固定步长。显式 `dt`／`integrator` 保留原值；步长减半差异作为污染控制保存。SLDG 的多次小步还增加重复投影，控制差异需按报告解释，不能一律称为纯时间误差。

`experiment="benchmark"` 执行一次传播，误差表是各速度分量的单分辨率误差。`Tables.Diagnostics` 给出总质量、物理 L2 与计时；`Tables.Velocity` 给出方向顺序和权重。显式输出目录导出可精确读回的表与元数据。绘图按独立 Figure 显示总密度和代表方向，接受态刷新保持原数值 owner；空间研究绘收敛图。GUI 参数说明与命令行取自同一入口。

## 支持边界与验证依据

当前实现处理 Cartesian 盒域、常值离散速度、一至三维 Grid 和标量 L2 空间。反射在 API 中具名拒绝非结构网格。一般斜墙会产生不同的速度镜像集合，辐射的宏微分解、谱角度表示和等离子体速度空间也各有额外合同；本设计不据此宣称这些专项已经具有镜面反射支持。

数学验证包括 [速度配对](../../tests/unit/sldg/TestSpecularVelocityMap.m)、[SL 联合转移](../../tests/unit/sldg/TestSpecularTransfer.m)、[迎风反射块](../../tests/unit/sldg/TestSpecularUpwind.m)、[完整求解与恢复](../../tests/numerical/TestSpecularAdvection.m) 和 [问题算例](../../tests/numerical/TestReflectionTransportExample.m)。重点是独立交叠长度、半周期高阶反射、正反长步、物理导数 dual、加权质量／能量／伴随、真实派生阶段和接受态一致性。

[benchmarkSpecularTransport](../../benchmarks/benchmarkSpecularTransport.m) 测量完整公开装配、长步与短步；复杂度分析不代替实际计时。区间搜索随约化后的实际交叠数变化，不随原始反弹次数逐次增长。各单元几何在一次调用内只构造一次，物理质量每单元一次，基函数表和质量不跨调用缓存。局部工作区及逻辑 sparse 输出大小不等于进程峰值内存。最终测量、源码身份及验收状态以[当前计划入口](../plan.md)链接的统一证据为准；本设计不记录临时通过数或未经测量的提速倍数。

当前数值研究、原生安装、源码身份和原始失败归档见[统一验收](../../outputs/checks/specular-transport-summary.json)。
