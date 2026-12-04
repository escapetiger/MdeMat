# 线性与非线性方程

`common.linalg.LinearSolver` 保存矩阵及可复用分解，`solveKrylov` 接受矩阵或列向量
线性作用。矩阵与选项只能通过 `setLhs`、`setOptions` 更新；更新使派生分解失效。
`settings()` 返回普通构造参数，不序列化运行中的分解。

`setLhs(A)` 的复用条件同时包含 `class(A)`、`issparse(A)`、`isreal(A)` 和
`isequaln` 数值相等。仅数值相等不足以复用：满/稀疏、single/double、
实数/显式零虚部复数之间的切换都要绑定调用者请求的矩阵表示，并使原分解失效。
同一表示和数值再次传入则保留已准备分解。开启 `recordHash` 时，绑定矩阵的摘要
随该更新一起提交；校验或摘要计算失败不会部分替换原矩阵。
`TestLinearMatrixIdentity` 用独立线性方程验证这些往返切换、摘要与分解状态，
`TestOdeStorageCache` 进一步检查积分器消费者中的满到稀疏切换。

`common.linalg.block` 的默认 `Storage="auto"` 保留原规则：所有非空块都稀疏时
产生稀疏输出，存在满存储非空块时产生满输出。调用者可显式选择 `"sparse"`
或 `"dense"`。显式稀疏构造直接对输入块取非零三元组；不先把满约束块逐个复制为
稀疏块。非空输入块的数值类仍须一致，稀疏构造支持 single/double 及其复数表示，
整数输入不会被静默提升为浮点类型。

设输出为 $m\times n$，块阵有 $r$ 行、$c$ 列，各块非零数之和为 $q$，
单块最大非零数为 $b$。每个数值的字节数 $v$ 按实际 single/double、实数/复数
取4/8/16；索引按8字节计。`MaxBytes` 默认仍为 $2^{30}$，COO 路径预检为

\[
B_{\rm COO}=(8+v)\max(1,q)+8(n+1)
 +(16+v)q+(32+v)b+8\{2(r+c)+2\}. \tag{L1}
\]

四项依次计最终 CSC、全局 COO 三元组、最大块的 `find` 三元组与 range/移位索引
临时量、尺寸/累计偏移轴。复杂数值一次预分配复存储，每块复制后立即释放 find/range
数组，避免上一块 scratch 滞留到下一次 `find`。L1 保守地同时计输出和块 scratch，
即使实现已在最终 CSC 构造前释放后者。预算包括这些显式构造缓冲，
不只计算最终稀疏矩阵载荷。

只有全部非空块均稀疏时，L1 超限后才尝试较低存储的 row-CSC 路径。记第 $i$ 块行
保守容量 $a_i$ 为各输入块的 `max(1,nzmax)` 之和，空块以1计，
$\bar a_i=\max(1,a_i)$，$z$ 为任意一块行中新建空 CSC 的最大总字节数，则该路径为

\[
\begin{aligned}
B_{\rm row}={}&\sum_i\{(8+v)\bar a_i+8(n+1)\}\\
 &+(8+v)\max(1,\sum_i\bar a_i)+8(n+1)+z\\
 &+8\{2(r+c)+2\}+24r+8(r+c). \tag{L2}
\end{aligned}
\]

L2 同时计保留行 CSC 与最终 CSC、临时空块、轴数组、三个估计向量及行/分块 cell
指针；不以 `nnz` 偷换输入的预留容量。预算测试逐项检查构造缓冲，
覆盖 single/double、实/复表示及精确容量边界。混合满/稀疏输入不能借此回退。

满存储路径保留原 $16mn$ 存储预算。超限仍抛出 `mdemat:linalg:BlockCapacity`。
稀疏预检包括上列构造数组负载和输出，排除输入数组、数组头及不可见的原生分配器工作区；
它不是后续 LU 填充、进程峰值内存或任意大规模系统求解耗时的保证。
ODE 增广阶段按实际微分主块的稀疏性显式选择存储，数学对应见
[公共时间积分](time-integration.md) 的 T5；通用 `block` 的自动策略不因此改变。

全局矩阵和右端的有限性用 `allfinite` 直接归约，保留原
`mdemat:linalg:NonfiniteSystem` 错误及失败前的有效绑定。
有限的复数实部/虚部不会仅因复数模长不可表示而被拒绝；NaN 或无穷分量仍须拒绝。
代码不在这两个入口显式建立与稀疏矩阵同轴的 `isfinite` 满逻辑掩码。
`TestSparseOperatorValidation` 以大稀疏对角系统的独立解、直接/Krylov 路径、
single/complex 表示及实部/虚部污染验证这一契约；这些聚焦验收不能替代完整应用默认运行。

对每个右端分别计算

\[
r=b-Ax,\qquad \rho=\frac{\|r\|_2}{\|b\|_2},\qquad
\eta_1=\frac{\|r\|_1}{\|A\|_1\|x\|_1+\|b\|_1}.
\]

成功要求所有分量有限且
`norm(r,2) <= max(absoluteTolerance,tol*norm(b,2))`。
验收使用对数二范数比较，相对指标保留共同分量尺度的显示计算；后向指标用对数一范数，
避免大/小量级的中间溢出或下溢把非零残差误当计算零。
零分子与零分母同时出现时指标为零；只有分母为零时为无穷大。
这些是浮点计算的残差指标，不是严格前向误差界。
矩阵自由作用没有可用的算子范数时，后向指标为 `NaN`；调用者可声明
`operatorNormBound`，报告同时标明范数来源。

原生 Krylov 的 `flag`、带方法定义的 `nativeRelativeResidual`、迭代向量和
`residualVector` 单独保留；适用时另算固定左度量的预条件相对残差，
不代替真实残差。GMRES 的 `maxIter` 是原生外层预算；完整重启空间时受维数约束。
PCG 要求 Hermitian 正定，MINRES/SYMMLQ 要求 Hermitian；其余方法也有各自的
原生支持范围，调用者负责正确选择。`auto` 的对角占优检查只是充分条件。
`nnzTh` 是显式阈值策略，不代表最优算法选择。`preconditioner="legacy"` 保留
`condTh` 阈值行为；`"auto"` 对稀疏矩阵尝试局部 ILU/IC，失败原因记入报告。

`luPivotTolerance` 显式控制稀疏直接 LU 的数值选主元阈值。它接受有限实标量或
两个元素的向量，各分量属于 $[0,1]$；标量只替换第一个阈值，第二个保持0.001，
`settings()` 和只读属性 `LuPivotTolerance` 保存规范化的满存储 double 行向量。
默认值 `[0.1,0.001]` 严格保留原 `decomposition(A)` 自动类型选择。
仅当实际算法为 direct、$A$ 稀疏且阈值非默认时，调用
`decomposition(A,'lu',LUPivotTolerance=...)`，明确请求 sparse LU。
因此默认稀疏 SPD、对角等系统仍可使用原生自动类型；自定义阈值的稀疏 direct
明确选 LU，满矩阵则继续原自动策略，Krylov 及其预条件不使用该控制。
参数及其默认含义见 [MathWorks R2025b decomposition 文档](https://www.mathworks.com/help/releases/R2025b/matlab/ref/decomposition.html)。

较小阈值可以减少填充，也可能损害数值稳定性；它不改变前述原方程真实残差验收。
本工具箱继续使用 native `decomposition` 的求解与内部改正，保留原生条件警告，
没有用未经改正的裸 LU 结果替代，也没有因该选项增加无限回退或正则化。
有效选项更新使缓存失效，非法更新保持此前设置、矩阵和分解。
`TestLuPivotPolicy` 以独立已知解的混合尺度稀疏边框系统、多复右端、复系数、
不相容系统和类型/缓存对照验证该合同。

`ApDghsScheme.initialize` 为时间积分器明确选择 `[0.1,1e-8]`，小 Poisson
求解器使用默认值。应用选择较小阈值时，仍须执行相同的原方程真实残差验收，
不能把某个阶段的成功推广为任意参数的稳定性保证。

非线性求根位于 `mdemat.common.optimize`，提供固定点、直接 Newton、
Newton–Krylov、预条件 Newton–Krylov 四个无跨调用状态入口。
它们复用本页的线性内核；外层真实 F、物理/工作线性残差、预条件残差与 native 返回量
分开记录，native 成功标志不能替代严格 forcing 或最终真实残差。
完整数学公式 O1–O12、当前 API/参数默认值、FGMRES、差分精度、生命周期、失败与
验证方法统一见 [固定点、Newton 与 Newton–Krylov](optimize.md)。

## QR 与系数工作区的操作边界

`LeastSquaresSolver` 持有一个已验证的矩阵及 QR 数值记录。
`setMatrix` 的候选分解通过轴和记录校验后才替换旧状态；`solve` 中的
`solveFactor` 仍是实际可覆写阶段，但阶段执行期间不能重入求解、reset
或替换矩阵。返回值必须是有限的 coefficient-by-field 数组并保留 RHS
的尾随轴。失败释放操作保护，旧矩阵和有效分解仍可使用。

派生 QR 构造器若有额外分解参数，应先调用无矩阵的父构造器，建立自己的
参数后再调用 `setMatrix`，避免在叶子状态未建立时开始分解。
`SpectralSpace` 和 `AngularSampleSpace` 的实际 factor/apply 阶段遵守相同
所有权原则，但各自维护局部实现：候选因子在实际作用成功、结果通过校验后
才进入缓存；活动阶段中的 Mass/Design/Projection 变更明确拒绝。

非线性构造入口只解析普通选项记录，不调用 Newton–Krylov 的完整规范化。
共同停止/缩放/线搜索验证与 fixed-point/Newton 类方法的控制分开；固定点
仍明确拒绝非默认 Jacobian、Krylov 和预条件策略，保留原诊断字段。


### 已认证 QR 的重复作用

`LeastSquaresSolver` 的 Factor 是私有普通值记录。`setMatrix` 在发布前完整验证实际
`factorizeDesign` 的返回记录；活动求解禁止重绑定或 reset。默认 `solveFactor`
因此可调用 `linalg/private/applyQrFactor`，避免每个 RHS 重复扫描已认证的 Q/R、尺度和排列。
公开 `solveLeastSquaresFactor` 仍对外部记录完整验证，再进入同一个数学核；没有两套 QR 公式。
对象入口继续检查 RHS、派生返回系数的轴/有限值，并在请求 report 时计算真实残差。
任何派生阶段自行替换因子时都须维持其数学前提；输出校验与操作清理保持不变。
