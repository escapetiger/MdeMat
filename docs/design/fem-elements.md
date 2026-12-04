# 基础有限元：元族、物理 dual 与完整消费者

本页补充[有限元数学接口](../mathematics/finite-elements.md)，定义仿射直边网格上的元族、物理 dual、方向和完整消费者。
[元族表](../fem-elements.csv)列出 family/cell/order 与接受范围。曲边、非仿射几何和 hp/AMR 不在当前支持范围。

## E1. 元族和阶数约定

| 元族 | 局部定义与全局拼接 | 支持范围 |
|---|---|---|
| Lagrange | simplex Pp／tensor Qp，实体点值，H1；P1 线性元和 Q1 多线性元是必需的基础闭环 | interval、triangle/tetra、Grid quad/hex，p=1…4 |
| Discontinuous | Pp/Qp 与已有模态／Gauss 节点表示，每单元独立 | p=0…4 完整矩阵；原有 DG 范围继续保留 |
| Crouzeix–Raviart | simplex P1，facet 平均值；H1 非协调 | triangle 3、tetra 4 个 DoF |
| Hermite | interval P3，端点 u 和物理 u'，H2 | 一维，4 个 DoF |
| Bogner–Fox–Schmit | rectangle Q3，顶点 u/ux/uy/uxy，H2 | 二维轴对齐 Grid，16 个 DoF |
| Morley | triangle P2，顶点值与边法向导数平均，H2 非协调 | 6 个 DoF |
| Bell | triangle 的18维受约束 P5；顶点值、梯度、Hessian；H2 | 固定18个 DoF，不是完整 P5 |
| Argyris | triangle P5；顶点 jet 至2阶，边中点法向导数；H2 | 经典21个 DoF，固定 p=5 |
| Raviart–Thomas | 法向矩，contravariant Piola，H(div) | simplex 和 tensor Grid，k=0/1 |
| Brezzi–Douglas–Marini | simplex [Pp]^d，法向矩与内部矩，H(div) | triangle/tetra，p=1/2 |
| Nédélec 第一类 | 切向矩，covariant Piola，H(curl) | simplex 和 tensor Grid，k=0/1 |
| Nédélec 第二类 | simplex [Pp]^d，切向矩与内部矩，H(curl) | triangle/tetra，p=1/2 |

`p` 是 Lagrange／BDM／Nédélec 第二类的实际多项式次数；RT／Nédélec 第一类用最低阶为0的 k。
RT0/N1(k=0) 含一次多项式；不能把它们误判为常量或拒绝为“p=0 仅 DG”。
描述中保存 `DegreeConvention/EmbeddedSubdegree/EmbeddedSuperdegree`。
`lagrangeElement(cell,p,conformity="L2",nodeSet=...)` 可构造不施加共享条件的节点元，
包括所支持的 Gauss 内点 variant；默认 H1 variant 必须具备相容的实体 dual。
scalar p=0 只接受 L2；factory 在构造时验证，Space 不为无效 dual 自动补造边界节点。
若用 Basix 做外部交叉验证，其 RT/N1 参数为 `k+1`，BDM/N2 为 p；不改本项目数学编号。
三维 C1 元、tensor BDM/N2 serendipity 族及其他任意高阶扩展不在当前接受表中。

元定义和方向参考 [Basix 0.10 API](https://docs.fenicsproject.org/basix/v0.10.0/python/_autosummary/basix.finite_element.html)
与[方向变换示例](https://docs.fenicsproject.org/basix/v0.10.0/python/demo/demo_dof_transformations.py.html)。
导数元的映射依据 [Kirby 的广义有限元变换论文](https://arxiv.org/abs/1706.09017)；
以下小矩阵 dual 构造是本项目的明确实施算法，不建立外部运行依赖。

## E2. CR、Hermite、Morley、Bell、Argyris、BFS

### 物理 dual 与构造算法

CR 使用归一化 facet 平均 \(\ell_F(v)=|F|^{-1}\int_Fv\)，对 P1 等于 facet 重心值。
Morley 使用 \(\ell_e(v)=|e|^{-1}\int_e n_e\cdot\nabla v\)，其中 n_e 为 canonical 全局单位法向。
对 P2 该泛函等于边中点法向导数；对一般函数，平均与中点取值不同。
默认 `dualVariant="edgeAverage"`，中点 variant 与其不同，不能静默互换。
它只共享顶点值和导数矩，不保证边上的函数或梯度逐点连续。

Argyris 使用每顶点
\(u,u_x,u_y,u_{xx},u_{xy},u_{yy}\)，加每边中点 \(n_e\cdot\nabla u\)。
全局 Cartesian 导数在邻单元间共用；边法向在 canonical 方向下共用。
u 与法向导数沿整边由这些信息确定，从而全局 C1；不要求整条边 Hessian 连续。

Bell 使用相同的每顶点六个 jet，另将每条物理直边上的法向导数限制为三次多项式：
\[
 V_K^{Bell}=\{v\in P_5(K):\ (n_e\cdot\nabla v)|_e\in P_3(e),\ e\subset\partial K\}.
\tag{E1}
\]
它包含 P4，维数18。子空间随物理几何改变，不能用任意固定参考 Bell 子空间的标量 pullback 替代。

构造统一使用参考坐标上的缩放候选多项式 q，物理坐标和导数用 J 转换；
u 梯度为 \(J^{-T}\widehat\nabla u\)，完整 Hessian 为
\[
 H_xu=J^{-T}\widehat H uJ^{-1}.\tag{E2}
\]
在倾斜和各向异性单元上直接施加物理 dual：

* Morley：P2 的6个候选，形成6×6 dual 矩阵 D，解 `D*T=I6`。
* Argyris：P5 的21个候选，形成21×21 D，解 `D*T=I21`。
* Bell：形成18个顶点 dual 行，加3个边约束行 C（物理法向导数的四次系数为0），
  解 `[D;C]*T=[I18;zeros(3,18)]`，得到21×18 T。用边参数的四次系数或等价正交多项式矩精确提取约束。
* Hermite：P3 的端点值／物理导数 dual；BFS：Q3 的四顶点物理 u/ux/uy/uxy dual；
  结构网格允许复用相同 J 对应的变换，不能漏掉导数的尺度。

`cellTabulation` 的物理基为 `q*T` 及其物理导数；数值上使用分解求解，不显式求逆。
对 derivative dual 的不同单位先做几何尺度平衡，再还原真实物理单位；记录未缩放残差和条件估计。
物理 dual identity、Bell 的 C*T=0、P4 重现和独立参考变换是首要 oracle。
构造依赖 recipe 和精确几何，不按近似 J 在全局缓存中混用。
public scatter 使用已变换的局部块，不再次乘 T。

### 导数数据和边界

`interpolateField` 对导数元接收普通 jet 记录：
`Value(X)`、`Gradient(X)`，需要时 `Hessian(X)`；每个函数返回本页 E4 的分量／点／单元／field 布局。
缺少必需导数时报错；不会隐藏有限差分、符号计算或自动微分。
Morley edgeAverage 只需 Value 和 Gradient；Argyris/Bell 需要 Hessian；BFS 读取相应混合导数。
制造解由解析 jet 提供，有限差分仅作独立诊断，不作构造依据。

夹持板对应 \(u=g,\partial_nu=h\)。`clampedConstraints` 从边上的有限元 trace 导出线性行 Bc=d，
再构成 \(c=Pz+g_0\)。不能把每个边界顶点全部 jet 一律固定为0。
对 Bell/Argyris，每条直边端点约束 u、u_t、u_tt、u_n、u_nt，Argyris 另约束边中点 u_n；
相应数据来自 g、g'、g'' 和 h、h'。光滑边上的 u_nn 保持自由；
角点组合两侧行并做小型 rank／相容性检查，不强行删除物理有效自由度。
BFS 每条边两端点约束 u=g、u_t=g'、u_n=h、u_nt=h'，
同时约束函数与法向导数的两条三次 trace；Hermite 夹持端点约束 u,u'；
Morley 施加顶点值和法向导数平均的离散夹持条件。
非齐次输入可提供边界 g/h 及所需切向导数，或显式光滑 extension jet；只施加 trace 决定的行。
消元按局部小块／稀疏关系进行，不通过全局稠密 nullspace 矩阵实现。

### 必需完整算例

`application.elliptic.solveNonconformingPoisson` 验证 CR，
`application.elliptic.solveBiharmonic` 验证一维 Hermite 梁及二维 Morley/Bell/Argyris/BFS 板。
夹持 biharmonic 选择 full-Hessian 形式
\[
 a_h(u,v)=\sum_K\int_K\overline{D^2v}:\mathbb C:D^2u,\qquad
 a_h(u_h,v_h)=\int_\Omega f\bar v_h.\tag{E3}
\]
默认 \(\mathbb C\) 为对称 Hessian 上的恒等映射；也支持明确的正定四阶弯曲张量。
这是 biharmonic／板验证问题，特定材料模型由应用提供。
对 Morley 不能把 E3 换成 `sum integral(conj(Delta v)*Delta u)`；
例如 q=x²−y² 的 Laplacian 为0，完整 Hessian 能量却为 \(8|K|\)，可作为独立辨别测试。
自然弯矩／剪力边界的通用 trace 形式及各向异性材料模型不由这里的算例隐含承诺；
非零夹持边界、旋转边和制造解必须独立验证。

## E3. H(div) 与 H(curl)

### 局部空间

令 \(\widetilde P_k\) 为齐次 k 次多项式，参考坐标为 \(\xi\)。simplex：
\[
 RT_k=[P_k]^d\oplus\xi\widetilde P_k,\quad BDM_p=[P_p]^d.\tag{E4}
\]
二维第一类 Nédélec：\([P_k]^2\oplus\xi^\perp\widetilde P_k\)；三维：
\[
 N1_k=[P_k]^3\oplus\{q\in[\widetilde P_{k+1}]^3:\xi\cdot q=0\},\qquad
 N2_p=[P_p]^d.\tag{E5}
\]
tensor RT 分量 i 为在 i 方向次数 k+1、其余方向 k 的 Q 空间；
tensor N1 分量 i 为在 i 方向次数 k、其余方向 k+1 的 Q 空间。
这些空间按向量多项式构造；tensor BDM/N2 属于另一类 serendipity 定义，不混同为 `[Qp]^d`。

RT/BDM 的 facet 法向矩与必要内部矩、N1/N2 的 edge 切向矩及必要 face／cell 矩，
按 canonical 实体坐标使用一致的正交多项式矩基；阶数和矩的积分／平均归一化固定在 descriptor。
具体 dual 列表由元族工厂生成并对照固定版本 Basix／独立多项式 rank 检验，不能只靠维数计数。
RT simplex facet moments 对 Pk，tensor facet 对 Qk；N1 edge moments 对 Pk；
BDM simplex facet moments 对 Pp，N2 edge moments 对 Pp。
支持两阶的内部矩按下表生成，负次数测试空间为空：

| 元族 | 内部矩测试空间 |
|---|---|
| simplex RTk | cell `[P(k−1)]^d` |
| simplex BDMp | cell Nédélec 第一类 index p−2；p=1 无内部矩 |
| triangle N1k | cell `[P(k−1)]²` |
| tetra N1k | 每面切向 `[P(k−1)]²`；cell `[P(k−2)]³` |
| triangle N2p | cell RT(p−2) |
| tetra N2p | 每面切向2D RT(p−2)；cell 3D RT(p−3) |
| tensor RTk | cell 分量 i 的测试在 i 轴次数 k−1、其余轴 k |
| tensor N1k | 3D face 的两切向测试分别 Q(k,k−1)、Q(k−1,k)；cell 分量 i 在 i 轴 k、其余轴 k−1 |

实体嵌入、单位切向／法向与面参数 Jacobian 均由几何给出。
高阶内部矩不能用任意挑几行补足 rank 替代合法 dual。

### Piola 与方向

\(J=DF_K\)，\(\delta=\det J\) 保留符号，物理积分测度使用 \(|\delta|\)：
\[
 v_{div}=\delta^{-1}J\widehat v,\quad
 \operatorname{div}_xv_{div}=\delta^{-1}\widehat{\operatorname{div}}\widehat v,
\tag{E6}
\]
\[
 v_{curl}=J^{-T}\widehat v,\quad
 \operatorname{curl}_xv_{curl}=\begin{cases}
  \delta^{-1}\widehat{\operatorname{curl}}\widehat v,&d=2,\\
  \delta^{-1}J\widehat{\operatorname{curl}}\widehat v,&d=3.
 \end{cases}\tag{E7}
\]
Jacobian 正定向归一化与用户局部顶点重排必须显式追踪；不能将 Piola 中 delta 换成 abs(delta)。
逆映射为 H(div) 的 \(\widehat v=\delta J^{-1}(v\circ F)\)，
H(curl) 的 \(\widehat v=J^T(v\circ F)\)。若 \(G_{ij}=\partial_jv_i\)，仿射下
\(G_x=(J/\delta)\widehat GJ^{-1}\) 或 \(G_x=J^{-T}\widehat GJ^{-1}\)，分别对应两类 Piola。
outward normal 满足 \(n\,dS=|\delta|J^{-T}\widehat n\,d\widehat S\)，
因此反向映射的法向 Piola 通量带 sign(delta)；canonical dual 的符号由 `cellTabulation` 一次吸收。
当前 Triangulation 的正定向重排要保留其精确置换关系；负 determinant 的独立映射测试不能省略。
测试使用独立定向重排与 affine analytic field 验证通量／环流不变。
全局 H(div) 共享法向矩，H(curl) 共享切向矩；不要求整个向量逐点连续。
edge reversal、facet rotation/reflection 通过真实矩基的拉回生成排列／符号／小稠密变换。
四面体较高阶切向面矩必须包含非排列例子；变换闭合、逆变换及组合作用都要测试。

### 稳定配对、离散复形和边界

混合 Poisson 的必须验证配对为 RTk/DG Pk、BDMp/DG P(p−1)，tensor RTk/DG Qk。
先验证 div 像空间和 rank，再验证以 H(div) flux 范数、L2 pressure 范数定义的离散 inf-sup 及随 h 的行为。
不把未缩放矩阵最小奇异值当 inf-sup 常数；常数核按物理边界／分量处理。

RT/N1 配套的梯度／curl／div 用独立多项式基建立离散复形：三维为
\(\mathbb R\to P_{k+1}\xrightarrow{grad}N1_k\xrightarrow{curl}RT_k\xrightarrow{div}P_k\to0\)，
tensor 将 P 换为 Q；二维为 P(k+1)→N1k→Pk 的 grad/curl 链，
或 P(k+1)→RTk→Pk 的 rotated-grad/div 链，tensor 同理。
验证 curl grad=0、div curl=0 及可缩、边界条件匹配测试域的 exactness。
全局非平凡拓扑可能有 harmonic spaces，不以维数差强行判错。
**普通点值 Lagrange 插值与矩插值不普遍构成 commuting 图。**
为 RT/N1 第一类复形提供独立 `interpolateCochain`，接受足够光滑的数据：
H1 的 P(k+1) 使用顶点值、edge P(k−1) 矩；二维 cell 为 P(k−2)，
三维 face 为 P(k−2)、cell 为 P(k−3) 矩；
tensor Q(k+1) 使用各维实体内 Q(k−1) 矩。再解这些泛函在原 Lagrange 基上的小系统，
把结果转换为普通 nodal 系数，不改 Space 的节点／dual。
Hcurl、Hdiv 使用上述 canonical 矩插值；末端 L2 用对应 Pk/Qk 矩投影。
在 k=0/1 的规定空间、相容的实体积分与足够光滑输入下，按分部积分验证 grad/curl/div 的 commuting identities，
并检查插值前后的多项式 exactness。对其他组合只声明已验证的性质。
这个接口和点值 `interpolateField`、正交 `projectField` 的语义分开；
不能将中间 H1/Hcurl/Hdiv 上的普通 L2 投影假作 cochain projection，末端 Pk/Qk 的矩投影则是本构造的一部分。
离散导数的 coefficient map 由 target dual 施加到源基的导数形成；weak derivative 矩阵若作为中间量，
需解 target mass 才能转成 coefficient map。兼容末端 L2 top-form 的 determinant 归一化与既有 identity DG 基
通过显式基变换对应，不静默修改DG 的系数。

`normalTraceConstraints` 对 H(div) 用 prescribed flux 的 facet moments；
`tangentialTraceConstraints` 对 H(curl) 用 prescribed tangential field 的 edge／face moments。
它们定义 essential trace，不是所有边界向量值的逐点固定。
normal 输入为 scalar flux callback `1×nq×nf×nFields`；tangential 输入统一为物理 Cartesian 向量
`d×nq×nf×nFields`，由 facet 的 canonical tangent frame 投影后取矩，不猜输入属于哪套局部坐标。
对应 natural scalar／vector trace 由 weak form 进入 boundary load，normal 和 tangent 的符号与物理单位在 application 声明。
匹配周期需同时应用实体映射与矩方向变换；保持原有平移周期范围。

### 必需完整算例

`application.elliptic.solveMixedPoisson` 选择 \(\sigma=-\kappa\nabla u,\ div\sigma=f\)，
其中 kappa 均匀 Hermitian 正定。
令 \(B_{ij}=-\int\bar q_i\,div\tau_j\)，则
\[
 \begin{bmatrix}M_{\kappa^{-1}}&B^*\\ B&0\end{bmatrix}
 \begin{bmatrix}\sigma\\u\end{bmatrix}
 =\begin{bmatrix}-g_D^{trace}\\-b_f\end{bmatrix}.\tag{E8}
\]
normal flux 为 essential、pressure Dirichlet 为 weak trace。检查每单元守恒、真实通量、
pressure/flux/div 误差与规范，不用另一套局部后处理替代实际解的检验。
这里 \(g^{trace}_{D,j}=\int_{\Gamma_D}g_D\overline{\tau_j\cdot n}\)。
全 flux 边界检查 \(\int_\Omega f=\int_{\partial\Omega}g_\sigma\)，并逐连通分量固定 pressure 均值；
与公共 scalar F6 的 gradient-flux 约定关系为 \(g_\sigma=-g_N\)。

`application.electromagnetic.solveCurlCurl` 解决
\[
 \int\overline{curl v}\cdot\mu^{-1}curl u+\alpha\bar v\cdot u
 =\int\bar v\cdot f,\qquad\alpha>0.\tag{E9}
\]
mu-inverse 为均匀 Hermitian 正定、alpha 为正实数；在这些条件下使用切向边界并验证2D标量 curl／3D向量 curl 和 H(curl) 误差。
正移位用于明确消除梯度核；alpha=0 必须有显式 gauge/nullspace 机制或拒绝，
不能悄悄加小对角项；不把本验证问题宣传为完整时域 Maxwell 物理模型。

## E4. 求值与装配接口

保持 `C=ng×nFields`。令 nv 为内在物理值分量（scalar=1、Hdiv/Hcurl=d），nl 为局部 dual 数。
结构化 records 防止 singleton 轴丢失，函数帮助必须描述所有轴：

| 物理 tabulation／结果 | 轴顺序 |
|---|---|
| basis values / gradients | `nl×nv×nq×nb` / `nl×nv×d×nq×nb` |
| scalar Hessian / vector divergence | `nl×d×d×nq×nb` / `nl×1×nq×nb` |
| vector curl | `nl×nCurl×nq×nb`，2D nCurl=1，3D nCurl=3 |
| evaluateField / evaluateGradient | `nv×nq×nb×nFields` / `nv×d×nq×nb×nFields` |
| evaluateHessian / evaluateDivergence / evaluateCurl | `d×d×nq×nb×nFields` / `1×nq×nb×nFields` / `nCurl×nq×nb×nFields` |
| scalar 快路径 | 可用既有 `nq×nb×nFields` 布局，但由显式 `valueLayout="scalar"` 请求；不随 nv 自动 squeeze |

统一默认 `valueLayout="componentsFirst"`，scalar 布局由调用者显式请求；
State 行数仍按 ng 校验，采样／画图先重构 nv，再按物理分量选择，不能把系数列当向量分量。
`interpolateField(space,field)` 以 nv×nq×nb×nFields 的物理输入或相应 jet 施加 dual，
`projectField` 组装 vector/scalar load 后解全局质量。
`evaluateGradient` 对向量元返回逐单元完整导数，不表示全局 H1 正则性；Hessian 对支持的 scalar 元公开。

| 公共入口 | 数学作用／系数 |
|---|---|
| `assembleMass(test,trial,coefficient=R)` | \(\int\bar v\cdot Ru\)，R 可 scalar I 或 nv×nv；load 为 \(\int\bar v\cdot f\) |
| `assembleStiffness` | scalar／明确 H1 分量的 gradient diffusion/reaction，沿用原合同 |
| `assembleHessian(test,trial,coefficient=C)` | E3 的完整 Hessian 及四阶 `d×d×d×d` 张量；默认对称 Hessian 上 identity |
| `assembleDivergence(testScalar,trialHdiv)` | 正号 \(\int\bar q\,div\sigma\)；E8 的 B 由 application 显式取负号 |
| `assembleCurlCurl(test,trial,coefficient=Nu)` | \(\int\overline{curl v}\cdot Nu\,curl u\)；2D Nu scalar、3D scalar I／3×3 |

对应 `applyMass/applyStiffness/applyHessian/applyDivergence/applyCurlCurl(test,trial,x,...)`
直接用局部核作用，`action="forward"|"adjoint"` 明确输入／输出空间；
矩形 divergence 不假设对称。约束作用为 P_test'*A*P_trial，非齐次 lift 单独进 RHS。

常量张量直接给定；cell record 使用唯一 ElementIds 和尾部 cell 轴；
callback 统一输入 X=d×nq×nb，输出为系数张量轴＋nq＋nb。
source 是 nv×nq×nb×nFields；jet gradient/Hessian 在 nv 后增加导数轴。
公共入口验证 rank、分量、有限值及记录身份，不根据相同元素个数猜数据对应。
test/trial 在相同物理点求值。公共局部块为普通 record：
`Values=nTestLocal×nTrialLocal×nb`、`BasisConvention="physicalDual"`、
`TestSpaceId/TrialSpaceId`、`TestElements/TrialElements`；载荷只有 test 身份。
public scatter 校验 convention 和选区身份，拒绝 candidate 表；private candidate fast path 在内部显式变换，
不把未标记的裸数组塞入 public 路径。这是每 batch 的轻量元数据，不给每个局部矩阵建立对象。
Hessian 保留 d×d 两轴，避免 Voigt 中 xy 因子2遗漏；若后续引入压缩表示必须另定义加权合同。

## E5. 测试、误差和接受门槛

所有 family/cell/order 组合必须完成：独立多项式 rank／unisolvence、解析导数与积分、
适用 trace 拼接、局部方向重排、稀疏／matrix-free／复数 adjoint、拒绝非法组合、记录恢复。
Bell 额外检验物理法向约束与21→18转换；Argyris/Bell 测试 skew、旋转、非均匀尺度；
Piola 测试有符号 determinant 和真实法／切向积分，不能只比较默认正交网格。

误差范数按空间定义：
\[
 \|e\|_{H(div)}^2=\|e\|_0^2+\|div e\|_0^2,\quad
 \|e\|_{H(curl)}^2=\|e\|_0^2+\|curl e\|_0^2,
\]
板元的 broken H2 半范数为逐单元完整 Hessian 的 L2 范数。
在形状正则的仿射网格、足够的 primal／dual 正则性、求积／求解误差充分小的制造解上，
接受门槛如下；所有阶均为 h 渐近阶，观测接受方式见[收敛验证](../mathematics/fem-validation.md)，不对奇异域／奇异解作相同承诺：

| 元族 | 需验证的误差阶 |
|---|---|
| CR P1 | L2=2、broken H1=1；矩平均拼接和通量收支 |
| Hermite P3／BFS Q3 | L2=4、H1=3、H2=2 |
| Morley P2 | L2=2、broken H1=2、broken H2=1；不套用 Lagrange P2 的 L2=3 |
| Bell | L2=5、H1=4、H2=3；完整 P4 重现 |
| Argyris P5 | L2=6、H1=5、H2=4 |
| RTk／tensor RTk | 光滑场的 L2 与 div 逼近至少 k+1；混合 pressure 至少 k+1 |
| BDMp | 光滑 flux L2 至少 p+1、div 和未后处理 pressure 至少 p |
| N1k／tensor N1k | 光滑场插值 L2／curl 至少 k+1；E9 H(curl) 误差至少 k+1 |
| N2p | 光滑场插值 L2 至少 p+1、curl 至少 p；E9 H(curl) 误差至少 p |

Morley 的不同范数估计参考 [Hessian discretisation 的误差分析](https://arxiv.org/abs/1811.05429)。
向量元的“插值逼近阶”和“完整 PDE 解误差”分别记录；不能用前者替代后者，
也不默认 mixed pressure 或 N2 解的 L2 有额外超收敛。
对夹持板先选光滑且正则性适合的域与制造解；角点正则性不足时只用独立局部 exactness／能量估计作对应验收，
不能改松断言假装通过高阶 L2 定理。

性能分开计量：候选 basis 构造、dual 分解、物理 tabulation、方向矩、局部核、scatter、
约束、全局 solve、sampling 与 records。对完全相同几何可作用域内共享变换，
matrix-free 直接执行局部收缩，不先组全局矩阵再宣称无矩阵。
所有新 recipe/variant/degree/valueShape/map/orientation 信息须数值序列化；缓存和回调不入记录。
曲边和 hp 不阻塞这些直边固定阶组合的独立交付，也不能成为跳过已列组合的理由。
