# 输运与扩散

空间、质量归一化及数组约定见 [公共记号](README.md)。三个求解器共享 `custom.execution.SpatialState.Dofs.U : Nx × 1` 与 `custom.execution.MolScheme` 时间线。

## Euler 迎风 DG

`UwdgScheme` 对应保守输运问题

$$
\partial_tu+\nabla\cdot(a u)=0,\qquad u|_{\Gamma_-}=g_D,\quad
\Gamma_-=\{x\in\partial\Omega:a\cdot n<0\}. \tag{A1}
$$

当前求解器的 `advection` 是有限实数常向量，每个空间方向一个分量；公共装配器还具有独立的逐单元系数协议。取内侧 $u^-$、外侧 $u^+$，默认 `bias=a` 的面通量为

$$
\widehat{a u}\cdot n=(a\cdot n)\{u\}
+\tfrac12|a\cdot n|(u^- -u^+),\qquad
(\partial_tu_h,\phi)_K=(au_h,\nabla\phi)_K
-\langle\widehat{a u}\cdot n,\phi\rangle_{\partial K}. \tag{A2}
$$

周期面连接相对边；Dirichlet 仅在流入方向引入外侧 $g_D(x,t)$。`custom.dg.UpwindAssembly.assembleMatrix(field,bias)` 可把输运系数和选边方向分开，辐射微观块会使用此能力。实际系数系统是

$$
\dot U=L U+S(t),\quad
L=-\mathrm{UpwindAssembly.matrix}(a),\quad
S=-\mathrm{UpwindAssembly.vector}(a,a,g_D(\cdot,t)). \tag{A3}
$$

| 公式 | 代码入口 |
| --- | --- |
| A1、初值投影 | `AdvectionScheme.setup/configure`、`UwdgScheme.initialize` |
| A2 | `UpwindAssembly.assembleVolumeMatrix/assembleFluxMatrix/assembleFluxVector` |
| A3 | `UwdgScheme.setLinearTerm/setSourceTerm/computeSourceTerm/step` |

## 半拉格朗日 DG

`SldgScheme` 使用特征足点 $X(t_n;t_{n+1},x)$，对固定输运速度满足 $u(t_{n+1},x)=u(t_n,X(t_n;t_{n+1},x))$。`custom.sldg.SemiLagrangianAssembly` 对平移后的试验/测试单元交集积分，得到历史转移矩阵 $T_{n+1,n}\in\mathbb R^{N_x\times N_x}$ 和流入边界载荷 $b_{n+1,n}\in\mathbb R^{N_x}$：

$$
M_{n+1}U^{n+1}=T_{n+1,n}U^n+b_{n+1,n}. \tag{A4}
$$

这里的 $M,T$ 是质量回调协议，不应理解成普通的时变 $M(t)\dot U=0$。`computeM(tBegin,tEnd)` 返回 `[boundaryVector, transferMatrix]`；同一时刻调用返回左端质量。周期边界向量为空，非周期边界在时间区间内由特征流入提供。`SldgScheme.step` 只向公共时间推进器传 `M=obj.M`，多步/多阶段方法按自己的阶段和历史时间调用该协议。

转移块在交集上积分 $\overline{\phi_i(x)}\phi_j(X)$；完全出域的足点集合不会产生内部块。对跨越多个边界平面的特征，边界数据取距离目标时间最近的有效交点，即最后进入计算域的时刻；不能按面循环顺序覆盖交点。`assembleVector` 也可在尚未调用 `assembleMatrix` 时独立裁剪。

| 公式 | 代码入口 |
| --- | --- |
| A4、两时刻协议 | `SldgScheme.setMassTerm/computeM/step` |
| 单元交集、周期环绕、流入积分 | `SemiLagrangianAssembly.assembleMatrix/assembleVector` |
| CFL 或指定步长 | `SldgScheme.preStep`、`OdeIntegrator.setTimeStep` |

## 镜面反射输运

固定单速度标量方程缺少反向速度分支。镜面问题使用独立的
`specularTransportProblem(V,initial,weights=w)`，并复用 `solveAdvection` 的两个实际方法。
盒域壁面上以反射闭合的离散速度排列施加
\(f(x,v)=f(x,v-2(v\cdot n)n)\)，全部速度加权总质量守恒，分支之间可以交换质量。
SLDG 用展开域镜像交叠，迎风 DG 用边界未知量耦合；详细公式、初值 L2 投影、数组布局、
长步、伴随及 checkpoint 合同见[镜面反射设计](../design/specular-transport.md)。

## LDG 扩散

`diffusion.LdgScheme` 对应

$$
\partial_tu=\nabla\cdot(D\nabla u),\qquad
u|_{\partial\Omega}=g_D(x,t)\text{ 或周期边界}. \tag{D1}
$$

求解器接受有限实数正常数或 $d\times d$ 常数张量 $D$，并要求对称部分 $(D+D^T)/2$ 正定；非对称的常数反对称部分允许存在。标量按 $D I_d$ 解释，拒绝零、负值、非有限或形状不符的数据。定制 `custom.dg.EllipticAssembly` 另有 `d × d × Ne` 的逐单元系数协议，但求解器入口不默许这一额外形状。使用 [P2–P4](elliptic.md) 的消元块，质量归一化系统为

$$
\dot U=G_DU+b_D(t),\quad
G_D=\sum_r(D_{12}^{(r)}D_{21}^{(r)}+D_{11}^{(r)}),\quad
b_D=\mathrm{EllipticAssembly.vector}(D,g_D). \tag{D2}
$$

`LdgScheme.setLinearTerm` 设置 `L=G_D`，`computeSourceTerm` 直接使用边界载荷，`step` 调用 `TDisc.step(L=L,S=S)`。不要套用 Poisson 的负号；扩散的 $G_D$ 在正确稳定配置下应是耗散生成元。

已给定的 Dirichlet 数据产生 $b_D(t)$，与当前未知系数 $U$ 无关。
类和纯函数入口将它显式传成 `S=struct('timeFunction',@(t)b_D(t))`，使隐式格式解
$(I-ha_{ii}G_D)U_i=R_i+ha_{ii}b_D(t_i)$ 的线性系统。
这样不会在每次数值 Jacobian--向量积中重复装配同一阶段的边界载荷；阶段时刻、时间格式、
接受步长及默认容差都保持原定义。未知的 `S(U,t)` 函数句柄仍使用完整非线性阶段。
这是已知模型依赖关系的显式声明，不是基于回调参数数量的自动推断，也不缓存不同时刻的载荷。

格式的空间收敛阶、离散质量守恒和能量耗散依赖网格、通量及时间推进。周期离散常数模态/总质量、扩散生成元谱与制造解收敛是独立验收指标；显式推进还需要相应稳定步长。这里没有宣称任意通量选项和任意步长均稳定或保持正性。

## 时间分辨率策略

三个 Scheme 先检查显式 `dt`；只在 `dt=[]` 时由 `cfl` 选择物理尺度。记 $h$ 为网格最小边长、$p=\mathrm{xBasisOrder}-1$，则

$$
\Delta t_{\rm UWDG}=\frac{\mathrm{cfl}\,h}{(2p+1)\|a\|_1},\qquad
\Delta t_{\rm SLDG}=\frac{\mathrm{cfl}\,h}{\|a\|_1},\qquad
\Delta t_{\rm diffusion}=\frac{\mathrm{cfl}\,h^2}{d\|D\|_2(2p+1)^4}. \tag{T1}
$$

零输运速度采用剩余时间区间。最终步长还受推进器的终点截断约束。`mdemat.custom.dg.timeStepScale` 和运行报告的 `TimeStepPolicy` 给出实际使用的公式、请求步长和候选步长。SLDG 的尺度控制特征位移与精度，不是 Euler 型 CFL 稳定性障碍；T1 也不证明任意 RK 方法的绝对稳定性。离散算子谱、时间格式稳定域和独立时间收敛仍需分别验证。

保留的扩散研究例默认使用原来的固定 `dt`，不会为得到更好的收敛表而暗中缩短它。演化例精度表的 `Properties.UserData.ErrorScope` 因此明确记录“空间与时间的组合误差”。隔离空间误差需要先验证时间误差可忽略，隔离时间误差需要固定充分精细的空间离散。

## 独立计算入口

`mdemat.application.hyperbolic.advectionProblem/solveAdvection` 与 `mdemat.application.parabolic.diffusionProblem/solveDiffusion` 将物理数据、显式空间和调用方选择的 ODE 工作区分开。`solveAdvection(...,method="uwdg"/"sldg")` 分别使用 A3/A4 的原有公共装配；`solveDiffusion` 使用 D2。Dirichlet 数据接受有限数值常量、`g(x)`、`g(x,t)` 或原有 `g(x,t=time)` 回调，周期模型不接收额外 Dirichlet 数据。它们返回系数纯记录和质量/时间报告，默认没有观测或文件行为。所有单步/多步公共 ODE 类均作为显式工作区传入；数值元数据不隐含参考解。质量报告保留相对于问题初值的 `InitialMass/MassChange`；从检查点恢复时，额外的 `SegmentInitialMass/SegmentMassChange` 表示本次实际积分段的质量变化，避免把段变化和全程变化混为一谈。

`TestEvolutionInterfaces` 验证周期迎风三层空间收敛/质量、SLDG 常数传递、扩散正弦精确衰减/质量、双向单单元长步长的纯流入，以及不等边界 $[0,2]\times[-1,3]$、混合符号速度 $(2,-4)$ 下二维特征的独立进入时刻 $t_{\rm entry}=1-\min(x/2,(3-y)/4)$。`TestOdeScientific` 进一步验证 SLDG 指数流入数据的双时刻质量回调，初值和边界均来自独立的行波精确解。


## 仿射网格的保守特征转移

`SemiLagrangianAssembly` 的均匀 compiled tensor 核保留。其它 Cartesian Grid 的矩阵
使用可覆写的 `assembleGridMatrix`：各轴有序区间扫描定位真实交叠，再作矩形张量积分。
单纯形的矩阵及两者的入流载荷分别使用 `assemblePolytopeMatrix` / `assemblePolytopeVector`。
后者保留角点处正确的首次穿壁分区。详见[非均匀 SLDG 设计](../design/sldg-nonuniform.md)。
令 $\delta=a(t_{to}-t_{from})$，局部物理质量矩阵为 $M_K$，则

$$
M_K T_{KJ}=\int_{K\cap(J+\delta)}
\overline{\phi_K(x)}\,\phi_J(x-\delta)^T\,dx.
$$

Grid 的矩形交叠按每轴至少 p+1 个 Gauss 节点精确积分乘积，不经过凸剖分。
局部坐标避免大平移下的消减误差，认证仿射 Grid 不从舍入顶点重推间距。
通用凸交区域由真实单元半空间裁剪；二维凸多边形作三角扇剖分，三维用边界面和内部重心剖为
四面体。所有积分片使用足够阶数的公共求积；张量 Qp 在切分单纯形上的总次可达 dp，
不能误用仅适合 Pp 的求积阶。多片节点按点分块累积共轭矩，局部质量用 Cholesky 归一化。
无任何点值 departure 插值代替弱重叠转移。

Grid 的对面配对由其笛卡尔索引定义；单纯形周期域验证真实面平移配对。
长位移先按晶格约化，保留 $T1=1$、$w^TT=w^T$。
对凸域壁面 $n_i\cdot x\le b_i$，沿反向特征 $x-s\delta$ 的候选首次离域比例为

$$
s_i=\frac{b_i-n_i\cdot x}{-n_i\cdot\delta},\qquad
0\le s_i\le1,\quad -n_i\cdot\delta>0.
$$

按最小正 $s_i$ 的区域积分，在 $x-s_i\delta$ 与
$t_{to}-s_i(t_{to}-t_{from})$ 评估入流值；负时间方向同样使用有符号时间差。
非凸域会具名拒绝该入流策略，不能使用 bbox 替代真实墙面；Upwind 仍可按实际边界面求解。

`TestMeshAdvection` 使用独立有限体积重叠、P0–P2 周期质量/能量、三维长位移、
非均匀 Q2 跨块积分、正反大步时变入流和恢复失败反例验证这些合同。
`TestDualMeshEllipticParabolic` 验证三类物理装配的合法双网格组合。
`TestSldgCartesianTransfer` 进一步验证独立凸交叠对照、高阶与物理 Hermite 自由度、
大坐标平移不变性、P/Q/节点表示、真实派生阶段、事务回滚及完整求解器历史。

## 非结构网格上的层间误差

有精确解时仍直接在物理求积点比较；没有精确解时，
`common.fem.interlevelSamples` 在细网格求积点比较粗细场。张量网格保留原有排序快路径。
单纯形根据细单元内部点定位候选父单元，再验证全部细顶点确实包含于同一粗单元，
最后调用实际粗元的物理重构；同时验证物理体积一致。
这允许细化后的 DG 迹各自保留，不平均跳跃，不将相交但不嵌套的网格当成嵌套。
采样不作 Richardson 修正，`TestInterlevelMeshSamples` 验证一至三维多场多项式、真实跳跃和非嵌套拒绝。
