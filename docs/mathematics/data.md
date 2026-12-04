# 数据表示与数值 owner

数据层只保存定义清楚的数学值及拓扑查询所需缓存；共享数值工作态位于 `custom.execution.State`。
生成规则、离散、重建、求解和
方法历史由数值 owner 负责。公开形状是合同，不随 singleton/空批次使用 squeeze 改变。
使用示例见 [DataStructures](../../toolbox/doc/DataStructures.m)。

## 有限求积与有序采样

`data.sample.quadratureData(X,w)` 表示

\[
Q[g]=\sum_{q=1}^{N}w_qg(X_{:,q}),\quad
X\in\mathbb R^{d_c\times N},\quad w\in\mathbb R^N.
\]

允许有符号权重、零权重和重复点，不保证正性、精度或归一化。坐标图、目标测度、单位
和权重是否包含 Jacobian 由 Integrator/FEM/application 明确说明；角坐标行数不等于环境维数。
`samplingPlan` 的物理权重含 `abs(det J)`，面权重则按参考面的内禀测度解释。

`data.sample.fieldSamples` 表示有限有序集合 I、分量身份集合 C、坐标映射
χ:I→Rᵈ，以及 V:D→ℂ，D⊆C×I。χ 不必单射：同坐标可对应不同 DG 迹。
NaN 缺测是 owner 对部分定义域的编码，不是复数值；Inf/溢出须由消费者明确处理。
`Values` 为分量×点，`ComponentIds` 保持身份；`Coordinates` 与紧凑 `Axes` 二选一。
Axes 采用 ndgrid 列优先次序，不展开、排序或合并。Connectivity 引用采样列号。
utils 独立接收并验证原始值，不导入数据构造函数。

## 系数布局与模态身份

`data.index.blockLayout` 存储有序 Names/Shapes。对各块 Xₖ，

\[
n_k=\prod_j s_{k,j},\qquad o_k=\sum_{\ell<k}n_\ell,\qquad
u=[X_1(:);\ldots;X_K(:)],\qquad u_{o_k+(1:n_k)}=X_k(:).
\]

偏移、总长度由主尺寸推导；空布局、零长度块合法。owner 显式选择演化块与乘子，
不能用当前 struct 字段顺序推断。`SpatialState.coefficientLayout` 与 `historyDofs`
共享该合同，MolScheme 接收显式布局或物理重建回调。

这是参数空间的坐标双射，不保证到物理函数的重建单射。若两组基有交或权重为零，
`custom.kinetic.WeightedSumSpace` 的参数数目可能大于函数空间维数。模态行位置也不是数学标签；
各具体 basis 的 ModeLabels/ModeDegrees/modeInfo 明确 family、次序、正规化和缩放。
`modeInfo.MathematicsDeclared` 区分当前所有者声明的测度事实与未经声明的派生定义。
内置递推、Fourier、球谐和编译正交基给出各自的域、权重和归一化；改变真实阶段的
子类通过 `mathematicalContext` 声明自己的值记录。未知派生定义默认返回空 Domain/
IsNormalized 和 `Weight='unspecified'`，不因父类名称自动取得正交性或归一化结论。
该字段是明确声明，不是自动产生的数学证明或任意消费者可使用父族公式的证书。

## 映射、面与图

对 x=Fₑ(ξ)，`computeElementJacobians` 返回 Jᵢα=∂xᵢ/∂ξα，

\[
\nabla_xu=J_e^{-T}\nabla_\xi\hat u,\qquad dx=|\det J_e|\,d\xi.
\]

simplex 局部面 i 删除顶点 i；面点参数化、法向、参考权重、伙伴及置换共同决定
DG 迹，不能把局部面 ID 误当带符号边界系数。公共采样为 d×(nq·ne)，点优先、元素次之。
省略选择表示全体，显式 [] 表示空，重复/乱序选择保持逐项对应。
Geometry 的点判定、坐标变换以及 Grid/Triangulation 的参考点映射接受有限实数
single/double 坐标，single 在与所存 double 几何运算前精确提升。整数坐标在公共边界
明确拒绝，调用者需要自行选择显式转换；维数、拓扑与实体索引仍使用整数语义。
有限 Orthotope 的顶点按 bit 直接选择端点，即使 `upper-lower` 溢出也不污染可表示的
顶点坐标；无界域与展开预算的限制保持独立。

Graph 保存有序顶点/边身份、端点映射和嵌入；当前画边按无向语义解释，允许自环和重复边。
SeparableGraph 是带轴身份的积图：

\[
V=\prod_kV_k,\qquad
E=\bigsqcup_k\left(E_k\times\prod_{\ell\ne k}V_\ell\right).
\]

自环也保留自己的边身份。显式展开须核验数量/预算；它不是低秩张量表示。
HT 维度树另有 mode 覆盖和节点秩不变量，见 [低秩设计](../low-rank.md)。

simplex 周期匹配和网格细化由 `common.geometry.matchPeriodicFaces/refineMesh` 执行。
数据验证并保存匹配结果；simplex 周期记录保留 Bounds/Tolerance，缺少周期定义时不静默非周期细化。
数值叶 codec 本身保留并检查已提供的周期定义、格点平移与面/顶点关联，因此 FEM
Space 的直接数值恢复也能继续细化。`common.geometry.restoreMesh` 另外验证完整的
几何搜索结果；data 不依赖 common。较早格式只有已保存关系时，定义仍保持未知，
不能从邻接表伪造一个周期长度。
`Grid/Triangulation.findNeighborElements(ids,face,padding)` 只描述拓扑：
`padding="empty"` 返回缺失邻居，`padding="wrap"` 使用已有周期配对。
物理边界条件到 padding 的转换由 custom/application 决定，数据层不接收 Dirichlet 方程标签。
具体关系、认证规则与质量/常量检验见 [observation-and-mesh.md](observation-and-mesh.md)。

### 公共相交算法的距离与范围

`common.geometry.intersectSegmentPlane(p,q,a,b)` 求线段与 $a^Tx+b=0$ 的唯一交点。
输入列按实体配对，或一条线段对应多平面/一平面对应多线段；输出 `TF` 标识原配对，
`X` 仅按原顺序紧凑存储实际交点。非退化共面线段不是唯一交点；退化为平面内一个点时可返回该点。
中间平面运算使用 double 浮点计算；两个端点数组均为 single 时，交点及默认容差的 ulp 尺度保留 single 精度。其余数值端点提升为 double。

令 $s_0=a^Tp+b$、$s_1=a^Tq+b$，则

\[
t=\frac{s_0}{s_0-s_1},\qquad x=(1-t)p+tq,\qquad 0\le t\le1.
\]

分子与分母先由各乘积的二进制尾数/指数选择共同尺度 $2^{-k}$，而不是先计算可能溢出的
$a^Tx$、$q-p$ 或单位法向的偏移。物理距离容差 $\tau$ 相应变为方程尺度中的
$\tau\|a\|_2 2^{-k}$。异号端点使用凸组合，同号坐标使用有限差增量，避免有限交点被
中间的无限差污染。对丢失非零乘积且剩余抵消使给定容差无法解析的情况，返回明确的范围诊断，
不以 `found=true` 返回 NaN；这不是任意条件数下的精确点积算法。

默认距离容差逐线段计算，来自该段跨度和端点坐标的浮点间距；拼入远处实体不改变已有配对结果。
显式 `tol` 的物理距离单位及平面方程整体缩放合同保留。`intersectSegments` 同样保持逐配对距离尺度；
局部重复断言/未用形参的删除不改变退化、重合、重叠及广播规则。

## 时间与工作态

`common.ode.timeData/prepareTime/commitTime` 操作普通时间值。
准备要求有限且可表示的 Now<Next≤Final；成功数值步才提交，Count−1 为已提交步数。
积分器的 accepted history、质量转移、stage 及 Strang 有效半步均为方法数据，
不在 data 中建立时间类或通用队列。

`mdemat.custom.execution.State` 的 Dofs/Coefs/History 为标量 struct；快照与恢复边界核验数字、必要物理槽位、
轴及显式回调。各 owner 先计算完整诊断再提交。普通 struct 可以被修改，因此消费
外部记录时重新核验；不为弥补可变性添加监听器、字段注册框架或永久派生缓存。
