# FEM、SPM 与定制离散组件

FEM、FDM 与 SPM 共享函数表示、积分和线性代数，不使用统一的 Method/Space/Operator 基类。
详细定义见[有限元数学接口](finite-elements.md)、[有限差分](fdm.md)和下文的谱表示。

## 统一有限元

`common.fem.Element` 维护表示、验证和缓存不变量，`common.fem.element` 保存具体元族。原生工厂保存普通数值 recipe：
family、cell、显式 degree、实体 dual、ValueShape、嵌入多项式次数、映射和 variant。
`orthotopeExpansion(d,p,representation="modal"|"nodal",pattern="P"|"Q")`
采用 monic unit Legendre／Gauss 节点基、模式顺序和体／面求积；每轴基数为 `p+1`。
编译展开的 `Basis/RepresentationType/Mass/Design/Volume/Flux` 与原生 recipe 是两种具体表示，不能通过空表猜测另一表示的 dual。

`Space(mesh,element,conformity=element.Conformity)` 组合已有 Mesh 和相容的实体拼接。
L2 保留 \(I(a,K)=a+(K-1)n_l\)；共享空间按 canonical 实体泛函编号，不按坐标重合合并。
若 E 只 gather 公共 canonical dual 系数，T 将这些系数转为 candidate 系数，则

\[
 u_h|_K=q_K^{\mathsf T}T_KE_Kc=\Phi_K^{\mathsf T}E_Kc,\qquad
 A=\sum_KE_{t,K}^{*}A_K E_{u,K}.
 \tag{FE1}
\]

`dofIndices/gatherCoefficients/incidentDofs` 暴露真实关联关系；不存在共享 DoF 的单值反向映射。
`cellTabulation` 返回 Phi 的物理值、梯度、完整 Hessian、div 或 curl，恰好执行一次
几何、方向和物理 dual 修正。`scatterMatrix/scatterVector` 仅按 E 累加；
本地记录必须带 `BasisConvention="physicalDual"`、空间与选区身份，不能再次乘 T。
重复与重排选区保持原顺序，显式空选区保持空轴；外边界零邻居不进入公共求值/散射。

物理 scalar 导数为 \(J^{-T}\nabla_\xi q\)、\(J^{-T}H_\xi qJ^{-1}\)，
而物理 jet 元还需独立的 dual 小系统。Bell 的受约束 P5 空间随几何改变，包含 P4，
其 T 为矩形；它不是固定参考 Bell 函数的简单拉回。Morley 和 CR 分别共享法向导数平均／面值平均，
使用 broken 导数；多维 Hermite 只有 H1，BFS 限轴对齐矩形。
RT/BDM 用 \(J/\det J\)，Nedelec 用 \(J^{-T}\)；Piola 保留 determinant 符号，积分测度使用其绝对值。
canonical dual 法向／切向与每个单元的积分外法向分开。

系数为 `nGlobalDofs × nFields`，固有值分量 nv 是另一轴。
`evaluateField/Gradient/Hessian/Divergence/Curl` 使用明确的物理分量／导数／点／单元／field 轴。
`interpolateField` 施加 dual；需要导数时由调用者给解析 jet，不隐式差分。
`interpolateCochain` 是规定 RT/N1 链的矩插值，不能与普通节点插值或 L2 投影混同。
低层 `Element.eval/diff/project` 的 recipe 分支以参考单元的 dual 基为准；实际物理 jet、Bell 和向量系数经 Space 求值。
保留的 scalar `Space.eval` 返回扁平 `(nq*ne) × nFields`，`Space.diff` 仍是参考微分；
新消费者使用命名物理求值函数，避免把兼容接口当作物理梯度。
全局任意点由 `common.geometry.locatePoints` 返回所有 cell incidences；
`evaluateAtPoints` 默认拒绝多迹和域外点，`trace="first"/"all"` 与 `outside="nan"`
必须显式选择，不平均 DG 或裂缝两侧。定位仅支持当前直边仿射 Grid／simplex，按有界点批次执行。
物理域检查计入坐标／origin 与逆映射的舍入界；参考坐标模式保持严格容差。
正搜索容差只扩大候选集合，求值仍按实际单元的闭域检查过滤，不吸附坐标或隐式外推。
`samplingPlan` 提供正物理求积并绑定 Space／mesh／element／rule 身份；相同单元数不代表可复用。
原生 `sampleField` 保留 nv×points×nFields，观察适配器显式标记物理分量与 field 的行组合。
simplex 显示使用逐 cell connectivity 并保留重复迹，不跨孔洞或裂缝作全局三角化；
三维非结构点集只声明 scatter 能力。编译 Grid 的原有内部轴顺序与 nested-grid 数学保持。

`assembleMass/Stiffness/Hessian/Divergence/CurlCurl/Load` 分别实现真实物理弱形式，测试函数共轭。
`apply*` 对应同一局部核的 forward／adjoint 作用，支持不同 test/trial 空间。
体权包含 \(|\det J|\)，面权包含内在面 Jacobian；Qp 按每方向次数选求积，
向量族按嵌入多项式次数选规则。变量系数和非多项式数据仍需提高求积后的稳定性检查。
完整 Hessian 收缩保留两个混合项，不能用 Laplacian-only 形式替换 Morley 弯曲能。

`projectField` 的数学作用是 \(Mc=b[f]\)，`solveMass` 解一致质量系统。
独立仿射编译 L2 单元可约去两端同一 Jacobian 后局部解；共享实体的全局逆质量不是局部逆质量之和。
`multiplicationMatrix` 单独表示 \(M^{-1}M[a]\)。`referenceIntegral` 不含物理 Jacobian，
`mean` 还除以参考测度，`integrationWeights().'*C` 才是系数表示的物理线性积分；三者单位不同。

强值、周期、夹持 jet、法向矩和切向矩约束使用普通 sparse affine 记录
\[
 c=Pz+g_0,\qquad A_r=P_t^*AP_u,\qquad b_r=P_t^*(b-Ag_0).
 \tag{FE2}
\]
`reduceSystem/expandSolution` 执行约化与恢复。边界数据按实际 trace 施加，不能把
Bell/Argyris 平直边界的自由 u_nn 也固定，或把 H(div)/H(curl) 所有向量分量逐点固定。
纯 Neumann／全法向通量情形逐连通分量检查相容性和物理均值。

`application.elliptic.solveConformingPoisson/solveNonconformingPoisson` 分别解 H1／CR Poisson；
`solveBiharmonic` 以完整 Hessian 形式解 Hermite 梁或 Morley/Bell/Argyris/BFS 夹持板；
`solveMixedPoisson` 使用 \(\sigma=-\kappa\nabla u\)、\(div\sigma=f\) 的 RT/DG 或 BDM/DG 配对。
`application.electromagnetic.solveCurlCurl` 要求正质量 shift，保留规定切向 trace；
不把 alpha=0 隐式正则化。`application.parabolic.solveConformingHeat` 复用已有 ODE 质量积分，
固定 P 的非齐次边界保留 \(-Kg_0-M\dot g_0\)，并要求显式边界时间导数。
方程、符号、配对和边界量到函数的逐项对应见[完整消费者表](finite-elements.md#constraints-and-complete-equation-consumers)。

## 全局谱表示

`mdemat.common.spm.SpectralSpace` 直接拥有 `Basis/Domain/Measure/Projection/RepresentationType/Mass/Design`。
没有 FEM Element 包装。`Basis.eval(X)` 是模式×点表，复系数重构为

\[
u_N(X)=C^{\mathsf T}B(X),\qquad
G_{ij}=\langle\phi_i,\phi_j\rangle_\mu,\qquad Gc=b.
\tag{SP1}
\]

重构不共轭系数，Hermitian 内积共轭测试函数。
`common.spm.project(space,samples)` 和 `.projectSamples(samples)` 的输入首轴为积分点；
`.solveMoments(b)` 的输入首轴为模式。已知矩不是点样本，接口不会猜测二者。

`hermiteSpace(d,n,temperature=T)` 使用物理 Maxwell-Hermite 模式

\[
b_\alpha(v)=M_T(v)\prod_j\frac{\operatorname{He}_{\alpha_j}(v_j/\sqrt T)}{\sqrt{\alpha_j!}},
\qquad \langle f,g\rangle=\int\overline f g/M_T\,dv.
\tag{SP2}
\]

`HermiteProjection` 保存融合量 `WeightedBasis`、对数概率权和物理节点；
其 `projectRatio(g)` 接受调用者显式给出的 \(g=F/M_T\)，不从下溢的物理采样值做除法。
`physicalMoments(C,powers)` 返回物理速度矩，`innerProduct` 保留物理度量。
单独物理积分权不可表示时，读取 `.Weights` 明确报错，融合 Gram/比例投影/矩仍可使用。
归一化模式的解析 Gram 为单位矩阵，工厂不重复构造稠密 Gram。

`angularSpace` 只构造模态角空间，保留原实球谐排序、相位和归一化。
物理环境维数与坐标图维数不同：三维球面的输入是 `(mu,phi)` 两行。
S0 的 topology 表示至多两个独立模式；symmetry reduction 则是带声明积分测度的区间表示。

## 谱微分

`[D,targetBasis]=derivativeMatrix(basis,multiIndex)` 返回真正的目标基。
支持一维 Legendre、Chebyshev、概率 Hermite、实 Fourier 和物理 Maxwell-Hermite。
非闭合角微分与多维系数映射明确拒绝；既有多维基的点值 `diff` 不受影响。

实 Fourier 的模式顺序为 `1,cos,sin,...`，每频率对满足

\[
\binom{c'_{\cos}}{c'_{\sin}}=
\begin{pmatrix}0&\omega\\-\omega&0\end{pmatrix}
\binom{c_{\cos}}{c_{\sin}},\qquad \omega=2\pi k/(b-a).
\tag{SP3}
\]

物理 Hermite 不是仅降低次数的多项式微分：

\[
\partial_v^r b_n=(-1)^rT^{-r/2}\sqrt{(n+r)!/n!}\,b_{n+r}.
\tag{SP4}
\]

`differentiateCoefficients` 因而返回增阶的 `targetSpace`，不静默截断。
显式系数矩阵有独立的可表示范围；必要矩阵项溢出/下溢时明确拒绝。
融合点值微分可在这些独立因子不可表示而最终结果仍可表示时继续工作。

`collocationDerivative` 仅接受方阵满秩设计。定义
\(V_{qj}=\phi_j(x_q)\)、\((V_d)_{qj}=\partial^r\phi_j(x_q)\)，求 \(DV=V_d\)。
实现使用 QR 秩检查和线性求解，不显式求逆、不使用 normal equations。
矩形设计的最小二乘投影具有不同数学语义，不由该接口隐式生成。

## 定制组件与数据所有权

`custom.dg` 拥有具体 LDG 伴随块、带权伴随、椭圆组合和上风通量；
公共 FEM 只提供局部值、迹、质量投影与散射。`EllipticAssembly` 产生扩散符号的 G；
Poisson 应用使用 `-G`。带权伴随只认证当前一维实非零权及显式导数，不宣传为任意复权多维公式。
原生 L2 recipe 的实际入口是
[`recipeAdjoint`](../../toolbox/+mdemat/+custom/+dg/recipeAdjoint.m)／
[`recipeUpwind`](../../toolbox/+mdemat/+custom/+dg/recipeUpwind.m)：先形成物理体／配对迹弱块，
再解逐 cell 的物理质量系统，保留原 LDG/PDG penalty 和 bias 上风选择。
它们不把原方法改称 SIPG，完整 PDE 验证必须单独执行。
系数协议也是保留范围的一部分：编译 numeric 逐 cell D21 路径在两条迹上都使用测试单元的
A_K，表示 broken 的 A_K grad(u)，不保证系数跳跃处的全局守恒；编译 callback 和原生 recipe
D21 使用真实两侧系数，表示 conservative div(Au)。全局常 A 时这些协议一致，不能据此声称
分片 numeric 张量与 callback／recipe 路径普遍等价。上风项保留 own-cell a·n 约定。

`custom.sldg.CharacteristicElement` 是 `ReferenceElement` 外的裁剪 context，不继承 FEM Element。
Space 保存普通 Element；`SemiLagrangianAssembly` 独立拥有 context 与每次位移/时间调用的 pieces。
当前均匀 Grid、常速度范围内，原始参考 overlap 满足 \(B_{ref}(t,t)=M_{ref}\)，
不额外乘物理 Jacobian；inflow 和完整 stage/history 转移使用两个时间端点。
面裁剪使用内在测度，工作区不入持久记录，不与其它 assembly 共享隐式有效性。
非均匀 Grid 和原生 recipe Grid 的矩阵阶段为 `assembleGridMatrix`，按真实矩形交叠
求积并解各目标单元的物理质量，零位移返回单位阵。单纯形保持 `assemblePolytopeMatrix`，
非均匀入流保持 `assemblePolytopeVector` 的首次穿壁时间合同。
这两种归一化转移不再额外除参考质量；`transferEquation` 从同一实现的零位移取得左端质量。
数学公式、轴索引和继承边界见[专用设计](../design/sldg-nonuniform.md)。

`custom.kinetic.AngularSampleSpace`（由 `angularSamples` 构造）拥有原生角节点离散纵标表示。
其窄 RBF 只延拓已有节点，不承诺离网格角重构、谱收敛或保正。
`WeightedSumSpace` 组合两套可以重叠的表示；已知分量相减返回物理样本，不称为系数逆或直和。
`ScaledAffineSpace` 满足

\[
f(X)=\sum_j s_jC_j\phi_j(X)+s_GG(X).
\tag{K1}
\]

G 是在当前 X 上显式提供的数值方向；unit scales 表示无缩放 affine 情形。
方向反求要求 \(s_G\ne0\)，不把数值 G 伪装成独立全局函数。

`custom.execution.State/SpatialState/KineticState` 保留同一数值自由度、历史和显式 blockLayout 合同。
完整方程和物理工作态留在 application，公共 FEM/SPM 不导入 custom。

## 持久化与可信符号作者文件

公共 FE、SPM、custom kinetic 和 custom SLDG 各自拥有固定白名单 codec。
Element 和 Space 的记录保存实际方法身份、recipe 或显式基、conformity/canonical 编号、Mass/Design 与求积定义；不保存工作缓存。
函数、几何与网格 leaf 直接调用 `data.function/geometry/mesh` 的 owner codec；求积由
`common.integrate`、谱表示由 `common.spm`、定制组合由 `custom.kinetic/sldg` 各自恢复。
`custom.execution.State` 以固定白名单组合 owner，未知 tag 不 fallback 到 FEM；保存的类字符串不作为可执行构造入口。
SLDG 记录保存参考定义并重建独立 context。全局谱、原生角样本和 scaled-affine 记录分别表达不同数学对象；schema 版本由各自 codec 校验，QR 和运行缓存不写入记录。

`data.function.SymbolicFunction` 是独立的可信作者定义载体，仅保存 Variables/Expressions/DefinitionIdentity。
`common.symbolic.compileFunction` 产生普通编译记录，包含定义身份、阶列表和 Handles，不修改载体。
`saveFunction/loadFunction` 保存定义与编译设置；联合 compiled 时精确校验定义身份。
读取永不调用保存句柄，全部从受信任表达式重编译。
这些作者文件不属于通用安全数值 checkpoint，不能绕过 CompiledFunction 的严格资源语法。
