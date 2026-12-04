# 固定点、Newton 与 Newton–Krylov

本文对应 `mdemat.common.optimize` 的非线性求根与固定点算法，不实现目标函数最小化；
残差范数不是模型的目标函数值。具体方法类维护配置与接受结果，便利函数构造独立实例。

## 函数、数据与代码定位

```matlab
[x, stats] = mdemat.common.optimize.solveFixedPoint(G, x0, ...)
[x, stats] = mdemat.common.optimize.solveNewton(F, x0, ...)
[x, stats] = mdemat.common.optimize.solveNewtonKrylov(F, x0, ...)
[x, stats] = mdemat.common.optimize.solvePreconditionedNewtonKrylov(F, x0, ...)
```

参数可用 name-value 或一个 scalar struct。`x0` 是非空、有限 single/double 向量，
工作变量及输出 `x` 规范为列。`F(x)`、`G(x)`、`jvFun(v,x,F)` 返回同尺寸、同浮点类
的列；显式 Jacobian 返回同浮点类的有限方阵。single 不在热循环里静默提升为 double。
复数 Newton 必须显式设置 `derivativeDomain="complexLinear"`，声明当前 Jacobian/Jv 是复线性的；
仅凭复数数据类型或默认 `"auto"` 不作这一判断。一般非全纯模型先用
[`realifyResidual`](../../toolbox/+mdemat/+common/+optimize/realifyResidual.m)
变换为实系统，求解后由返回的 `unpack` 恢复物理变量。

选项按实际算法处理。固定点不使用 Jacobian、差分、Krylov、预条件或 damping
设置；它使用 `relaxation`。Newton 家族不使用 `relaxation`；直接 Newton 不使用
侧预条件、Krylov 方法选择/迭代预算。显式给出这些无效选项的非默认值会在评价
模型之前抛 `mdemat:optimize:OptionNotApplicable`；显式默认值仍兼容。
`lineSearch="none"` 不接受非默认的 `lineSearchOpts`。直接 Newton 的
`krylovOpts.tol/absoluteTolerance` 保留为既有直接线性求解/forcing 精度来源，
不因此启动 Krylov。不要把同一组算法专属设置无条件传给全部入口。

`krylovOpts.maxIt` 和别名 `maxIter` 在入口归一化一次，内部只保留 `maxIt`。
两者同时指定时须相等，否则抛 `mdemat:optimize:KrylovIterationConflict`。
这不改变 GMRES/FGMRES 的周期计数与其他原生方法的迭代口径。

| 公共函数 | 数学职责 | 导数/方向输入 |
|---|---|---|
| `solveFixedPoint` | 求 `G(x)-x=0` | 直接使用固定点残差，无 Jacobian |
| `solveNewton` | 显式矩阵 Newton/简化 Newton | `jacFun(x)` 或常矩阵 `jacobian`；二者互斥；缺省逐列数值 Jacobian |
| `solveNewtonKrylov` | 求根外层加 Krylov 线性子问题 | `jvFun(v,x,F)`、`jacFun(x)`、常矩阵或数值差分 |
| `solvePreconditionedNewtonKrylov` | 同一外层，要求有效预条件配置 | side/setup 记录或 M1/M2 |

后三者的便利函数构造具体方法，共享 `NewtonSolver` 的默认外循环和真实阶段，不维护跨顶层函数调用的 F、Jacobian、分解、预条件或迭代历史。
固定点保留独立残差循环。需要特化时直接使用具体方法对象并覆写相应阶段。实现定位：

| 数学组分 | 对应文件/局部函数 |
|---|---|
| 参数及默认值 | [`rootOptions`](../../toolbox/+mdemat/+common/+optimize/private/rootOptions.m) |
| Newton 外层、导数、预条件和 forcing | [`NewtonSolver`](../../toolbox/+mdemat/+common/+optimize/NewtonSolver.m) 的 `solveProblem` 及各真实阶段 |
| 固定点残差循环 | [`FixedPointSolver`](../../toolbox/+mdemat/+common/+optimize/FixedPointSolver.m) 的 `solveProblem` |
| 对数度量与真实残差验收 | `rootLogNorm`、`rootConverged`、`rootScaled` |
| 有界试探 | [`rootLineSearch`](../../toolbox/+mdemat/+common/+optimize/private/rootLineSearch.m) |
| 线性子问题 | [`common.linalg.solveKrylov`](../../toolbox/+mdemat/+common/+linalg/solveKrylov.m)、`LinearSolver` |
| 灵活 GMRES | [`FlexibleGmresSolver`](../../toolbox/+mdemat/+common/+linalg/FlexibleGmresSolver.m) 的 `flexibleSolve` |
| 结果合同 | 各具体求解器的报告组装与 [`rootFinish`](../../toolbox/+mdemat/+common/+optimize/private/rootFinish.m) |

## 缩放、真实残差和接受点

`variableScale`、`residualScale` 为正有限标量或匹配向量，分别定义正对角矩阵
\(D_x,D_f\)。不为这两个尺度建立统一 Operator 类：

\[
x=D_xy,\qquad \widehat F(y)=D_f^{-1}F(D_xy),\qquad
\widehat J=D_f^{-1}JD_x,\qquad s=D_x\delta y. \tag{O1}
\]

用户回调始终收到物理坐标 x。固定点时本节 F 表示 `G(x)-x`。设
\(R_k=\|D_f^{-1}F(x_k)\|_2\)，真正成功的判据为

\[
R_k\le\max\{\mathrm{fTol},\mathrm{relativeTolerance}\,R_0\}. \tag{O2}
\]

相对基准是本次调用的初始真实残差。默认 `fTol=1e-6,relativeTolerance=0`。
两者为零时，仅实际 F 每个原分量均为计算零才能成功，不接受尺度除法下溢制造的零。
实现通过实/虚分量的 log-sum-exp 二范数比较，避免 `Inf<=Inf` 或 `Inf/Inf`；
显示用 `fNorm/scaledFNorm` 仍可能为 Inf。必须物化的工作向量不能表示时抛
`mdemat:optimize:ScalingRange`，不私自改变单位。

显式工作矩阵的条目为 \(\widehat J_{ij}=J_{ij}d_{x,j}/d_{f,i}\)。
不能先物化 \(1/d_f\) 或允许一次中间下溢把最终可表示的条目变成零。
普通稠密路径保留直接乘除；危险的实/虚分量及稀疏非零条目分别用二进制尾数、
指数合成同一比值。零分量保持零，只有最终要求的分量确实溢出或舍入为零时
范围拒绝；不生成稠密的尺度乘积或对角矩阵。单位尺度直接使用原矩阵。

步长仅用于停滞诊断：

\[
\|D_x^{-1}(x_{k+1}-x_k)\|_2\le
\mathrm{xTol}+\mathrm{stepRelativeTolerance}
\max\{1,\|D_x^{-1}x_{k+1}\|_2\}. \tag{O3}
\]

O3 成立而 O2 未成立返回 `stagnation`。初值与最后一次允许的更新均检查 O2；
`maxIter=0` 仍评价初值。失败保留最后接受的 x 和对应残差，不返回拒绝试探点。
无搜索时非有限候选正常返回非收敛；初始非有限残差、形状/类错误或任意用户异常不吞掉。

## 固定点

\[
r_k=G(x_k)-x_k,\qquad x_{k+1}=x_k+\omega_k r_k. \tag{O4}
\]

默认 `relaxation=1`；固定正松弛可超松弛，但不保证任意映射收敛。
`lineSearch="backtracking"` 从给定 relaxation 开始按实际新 `G(trial)-trial` 回溯。
接受点的 G 值被缓存给下一轮，每次实际调用只计一次。极小 omega 产生的小步不等于小残差。
固定点不支持 Armijo，也不默认引入 Anderson、多初值或延续框架。

## Newton、矩阵和生命周期

\[
J_k s_k=-F(x_k),\qquad x_{k+1}=x_k+\lambda_k s_k. \tag{O5}
\]

`solveNewton` 用 `common.linalg.DirectSolver` 解矩阵子问题。
`jacobianUpdate="everyIteration"` 每轮刷新；`"frozen"` 或正整数间隔明确表示简化
Newton，仅 direct 入口支持。常 `jacobian` 只取得一次且在所有点视为当前导数。
矩阵表示/数值改变使 LinearSolver 分解失效。滞后模型不宣称每步精确 Newton 的二次收敛。

数值 Jacobian 复用已评价的基点 F，仍逐列使用前向差分；`mType="sparse"` 收集实际
非零列项，不先建 dense 再转 sparse，不使用任意截断阈值。dense/sparse scratch 均受预算。
没有结构信息就不猜 PDE 的稀疏模式，也不默认引入图着色或自动微分。

逐列差分的默认扰动幅度只由该列的缩放坐标决定，不能由无关的大坐标扩大；
矩阵自由方向 Jv 仍使用整个方向/点的幅度。显式 epsilon 的绝对方向扰动合同不变。
已提供稀疏 Jacobian 的可见保留存储按 `nzmax` 而不是 `nnz` 计费，包含调用者
预留但尚未填充的 CSC 容量。`estimatedJacobianBytes` 不是进程峰值，也不宣称包含
原生分解填充及全部缩放副本；数值 Jacobian 的构造 scratch 另按原有预检计算。

NK 中 `useMatrix=true` 使用显式矩阵并仍调用选定 Krylov；`equilibrate=true` 也请求显式
矩阵，缺少回调时构造数值 Jacobian。矩阵自由路径优先 `jvFun(v,x,F)`，其次 `jacFun(x)`
的矩阵作用，否则差分。`jacFun` 与 `jvFun` 同时给出时，这个优先级保持；`jacobian`
常矩阵也走显式路径。均衡可选 `dissect/amd/colamd/symrcm/none` 重排。

## Newton–Krylov 的严格 forcing

\[
\|D_f^{-1}(J_ks_k+F_k)\|_2\le
\max\{a_k,\eta_k\|D_f^{-1}F_k\|_2\},\qquad 0\le\eta_k<1. \tag{O6}
\]

`a_k=forcing.absoluteTolerance` 是 O6 的 Df 度量绝对容差。
`krylovOpts.absoluteTolerance` 则属于交给线性核的工作系统，两者不同。
外层尚未成功时，若 \(\max\{\eta_k,a_k/R_k\}\ge1\)，返回 `linearAccuracyLimit`；
否则零方向可能通过绝对精度门槛，不能称为下降方向。此比较在 log 域进行。

每次取得物理步后重新作用声明的当前线性模型，独立检查 O6。
`native flag=0` 不代替它；反之 flag 非零而实际方向通过 O6 可以接受，并保留原 flag。
不满足时返回 `linearFailure`，没有无界重试、静默放宽 eta 或默认 Jacobian 物化回退。

J 在这里是本次迭代实际使用的线性模型：解析显式、用户 Jv、数值差分，或 direct 明确选择的
滞后模型。数值差分检验不是精确导数证书，冻结矩阵也不自动是当前真 Jacobian。
`linearModelSource/derivativeCertificate` 分辨来源，不把近似模型 O6 冒称精确导数保证。
无论模型怎样，最终成功仍由真实 F 的 O2 决定。

fixed forcing 默认 \(\eta=\mathrm{krylovOpts.tol}=10^{-4}\)。可选
`forcing.mode="eisenstatWalker2"`：

\[
\eta_k^{raw}=\gamma(R_k/R_{k-1})^\alpha,\qquad
q_k=\gamma\eta_{k-1}^{\alpha},\qquad
\eta_k=\operatorname{clip}\!\left(
\max\{\eta_k^{raw},q_k\mathbf1_{q_k>\theta}\},\eta_{min},\eta_{max}\right). \tag{O7}
\]

初始 `eta0=.1,gamma=.9,alpha=1.5,theta=.1,etaMax=.9`，
`etaMin=sqrt(eps(workClass))`。要求
`0<=etaMin<=eta0<=etaMax<1,0<gamma<=1,1<alpha<=2`。
零残差先按 O2 退出，不计算其比值。正 etaMin、线搜索和噪声均限制严格渐近结论。

## 差分 Jv：自动阶数、二进制步和预算

令 \(r_v\) 为 `v./variableScale` 的实/虚分量最大幅值，\(u=v/r_v\)。
实数时这就是 infinity norm；复数采用实化分量约定避免 `abs` 中间溢出。
零方向直接返回同类零列且不调用 F。保留的前向公式为

\[
J_hv=\frac{F(x+hu)-F(x)}h\,r_v. \tag{O8}
\]

`differenceScheme` 实际支持 `auto/forward/central/central4`，默认 auto。
矩阵自由默认自动选择：当前 eta 至少为 `sqrt(eps(workClass))` 时使用二阶中心，
更紧时使用四阶对称 Richardson：

\[
C_hv=\frac{F(x+hu)-F(x-hu)}{2h}r_v,\qquad
Q_hv=C_hv+\frac{C_hv-C_{2h}v}{3}.
\]

前向/二阶/四阶非零作用基本成本分别为 1/2/4 次 F；精度检查可增加调用。
自动 h 的初始启发式为

\[
h_* = \epsilon_{mach}^{1/p}
\frac{\max\{1,\|D_x^{-1}x\|_{\infty,\mathbb R}\}}
     {\max\{1,\|D_x^{-1}u\|_2\}},\qquad
h=2^{\operatorname{round}(\log_2h_*)},
\]

前向 `p=2`、二阶中心 `p=3`、四阶中心 `p=5`。
二进制量化与启发式相差至多 sqrt(2)，改善可精确表示线性状态的差商尾噪；
它不是一般导数的误差证书。默认扰动有至多 8 次可表示性搜索，每次仍检查有限和实际变化。
精度 refinement 的倍增/减半继续保留二进制步。

非空 `epsilon` 使用显式前向差分合同
`[F(x+epsilon*v)-F(x)]/epsilon`，不做阶数自动选择或二进制量化。
显式数值 Jacobian 的逐列方向保持前向算法，与矩阵自由 auto 阶数分开。
不可表示的显式扰动抛 `mdemat:optimize:UnrepresentablePerturbation`。

`residualNoise=delta` 声明物理 F 二范数的评价噪声上界，默认 0；
Df 下的保守界是 \(\widehat\delta=\delta/\min_i(D_f)_{ii}\)。差分使用保守噪声放大界

\[
\nu_h=2\widehat\delta |r_v|/|h|.
\]

`differenceCheck="stepHalving"` 比较 h 与 h/2 对应的选定差分：

\[
e_h=\|D_f^{-1}(J_{h/2}v-J_hv)\|_2,\qquad
\tau_v=a_{diff}+r_{diff}\max\{\|D_f^{-1}J_hv\|_2,\|D_f^{-1}J_{h/2}v\|_2\}.
\]

仅当经验差和更细步噪声界都不超过 tau 才通过。默认
`differenceRelativeTolerance=eps(workClass)^(1/4),differenceAbsoluteTolerance=0`。
噪声超标增加 h；仅经验差超标减小 h；不重复已试步，最多
`maxDifferenceRefinements=4` 次调整。`differenceCheck="none"` 不做 h/2 比较，
但显式非零 noise 仍检查噪声界并使用相同有限预算。失败返回 `differenceAccuracyLimit`。
`empiricalJvCheckPassed` 是经验检查结果，不能当作严格导数误差证明。

## 工作坐标与预条件器

尺度和可选均衡/重排合成

\[
A_w=LJ_kR,\qquad b_w=-LF_k,\qquad s_k=R d_k.
\]

不均衡时 `L=Df^-1,R=Dx`；均衡后另含稀疏 E/T 和排列。
原坐标线性残差 `J*s+F`、工作残差 `A_w*d-b_w`、预条件残差、native method-specific
残差和非线性 F 是五种不同量。O6 必须在 Df 未预条件度量下判断，不能只看均衡残差。

预条件记录示例：

```matlab
P = struct('side',"split",'left',leftInverse,'right',rightInverse, ...
    'setup',setupCallback,'update',"everyOuter",'updateEvery',1, ...
    'variableRight',false);
```

矩阵或 `decomposition` 表示 `P\v`；固定句柄为 `apply(v)`，可变右句柄为
`right(v,inner)`，不是乘以 P。未使用侧为 `[]`。sides 作用于工作坐标：

\[
B_LA_wB_Rz=B_Lb_w,\qquad d=B_Rz. \tag{O9}
\]

`side` 为 `none/left/right/split`，与有效记录必须一致。
`[prepared,nextState]=setup(ctx,previousState)` 返回恰有 `left/right` 的记录；
setup 不得更改 side、variableRight 或所选 Krylov 方法。
`update="once"/"everyOuter"/"interval"` 仅在接受点外迭代边界应用；interval 由正整数
`updateEvery` 控制。ctx 含物理 x/F、外序号、尺度、坐标说明、Jacobian/Jv 与 L/R 访问器。
零参 `ctx.jacobian()`、Jv、L/R 都绑定 setup 点/矩阵快照，不在固定逆作用闭包中悄变；
`ctx.jacobian(point)` 可显式请求另一物理点。顶层不同调用不共享 setupState。

`krylovOpts.M1/M2` 仍支持矩阵或 `M(v,jacFun,x,userData)` 物理逆作用，
保留当前物理点和 Jacobian 上下文及原均衡映射。M1/M2 不能与 side record 混用，
非单位尺度与 M1/M2 组合时需先显式转换到工作坐标记录。native M1/M2 不是任意两个独立左右侧。

| 方法 | side 记录的支持 | 必须满足的结构 |
|---|---|---|
| gmres | 固定 left/right/split，通过明确工作变换 | 一般方阵，固定线性逆作用 |
| bicgstab/bicgstabl/cgs/tfqmr | right-only 映到原生右预条件 | 一般方阵，固定逆作用 |
| pcg | left-only 用原生正定预条件机制 | A 与 M 为 Hermitian 正定 |
| minres/symmlq | left-only 用原生保持结构机制 | A Hermitian、M 正定 |
| fgmres | 固定 left、固定或可变 right | 一般方阵，left 固定 |

结构性质由调用者承担，采样不能证明 Hermitian/HPD。
可变右只能选择 `fgmres`；不支持可变左，不把普通 GMRES 伪装为 flexible。
其它 native 方法的任意 split 记录被明确拒绝；M1/M2 保持其方法合同。

## FGMRES 与 linalg 的独立验收

\[
z_j=B_{R,j}v_j,\quad w_j=B_LA_wz_j,\quad
B_LA_wZ_m=V_{m+1}\overline H_m,\quad
d_m=d_0+Z_m\arg\min_y\|\beta e_1-\overline H_my\|_2. \tag{O10}
\]

保存右作用后的 Z，不能只保存 V 后应用一个最终逆作用。
实现采用共轭内积的 modified Gram–Schmidt、必要重正交和 complex unitary Givens。
每次候选检查原方程真残差，近 breakdown 只有它达标才成功。
`inner` 含 `linearSolveId/cycle/iteration/totalIteration`；当前外点由 setup 闭包绑定。

`solveKrylov(A,b,...)` 接受同浮点类矩阵或单列作用及多 RHS，逐列验
`norm(b-A*x)<=max(absoluteTolerance,tol*norm(b))`，使用 log 范数避免范围误判。
native 有效容差不小于工作 eps，但 requested/effective 分列；请求零容差时只接受计算零，
不能以 native 有效 eps 偷换真实判据。native flag 与真残差独立。

GMRES/FGMRES 的 maxIter 是重启轮数，restart 是空间宽度，完整 n 维空间时轮数至多 n。
FGMRES 有确切总 Arnoldi 步数；native 只给返回点序号时总工作量为 NaN。
极大有限 rhs 的 FGMRES 同时幅值归一 A/b 的 Arnoldi 工作系统，仍独立检验原方程。
`residualVectorNormalizationScale` 解释历史单位；算术范围失败 `arithmeticRange`
与左逆作用使非零残差变零的 `invalidPreconditioner` 分开。

## 阻尼与线搜索

Newton 从 `damping` 开始，固定点从 relaxation 开始。保留的 backtracking 检查

\[
\|D_f^{-1}F(x+\lambda s)\|_2\le
(1-c\lambda)\|D_f^{-1}F(x)\|_2. \tag{O11}
\]

Armijo 用求根 merit，不能把驻点自动当作根：

\[
\psi(x)=\tfrac12\|D_f^{-1}F(x)\|_2^2,\quad
\psi'(x;s)=\Re\langle D_f^{-1}F,D_f^{-1}J_{current}s\rangle<0,
\quad \psi(x+\lambda s)\le\psi(x)+c\lambda\psi'(x;s). \tag{O12}
\]

当前用户 Jv 优先提供真实斜率；否则本次迭代刷新且由用户给出的显式 Jacobian/常矩阵可用。
只有数值差分或滞后矩阵而无当前用户 Jv 时抛 `UnsupportedArmijoSlope`，不冒称当前导数。
非下降方向返回 lineSearchFailure。比较先除以当前残差范数平方，避免 merit 平方溢出。

默认 `lineSearch="none",damping=1`；backtracking/Armijo 的
`minStep=1e-8,contractionRate=.5,maxSteps=40,sufficientDecrease=1e-4`。
每次缩步乘 contractionRate；最大试探数、最小步和不可表示更新均有界。
实际评价的试探计 `lineSearchTrials`，候选坐标已非有限时不会虚增 F 调用。

## 当前参数默认值

| 参数组 | 默认及范围 |
|---|---|
| maxIter | 30，非负整数，接受点更新预算 |
| fTol/relativeTolerance | 1e-6 / 0，非负有限 |
| xTol/stepRelativeTolerance | 1e-10 / 0，仅停滞 |
| variableScale/residualScale | 1 / 1，正有限标量或匹配列 |
| relaxation/damping | 1 / 1；前者正，后者属于 (0,1] |
| useMatrix/mType | false / sparse |
| jacFun/jacobian/jvFun | [] / [] / [] |
| jacobianUpdate | everyIteration；仅 direct 可 frozen 或正整数间隔 |
| epsilon | []；非空为正有限绝对方向步 |
| krylov | gmres；支持八 native 和 fgmres |
| krylovOpts | tol=1e-4,maxIt=max(2*n,40),maxIter=[],restart=min(30,n),M1=[],M2=[],userData=struct(),absoluteTolerance=0 |
| forcing | fixed,eta=[]（取 krylov tol）,absoluteTolerance=0；adaptive 参数见 O7 |
| lineSearch/lineSearchOpts | none；有界参数见 O11/O12 |
| equilibrate/reorderingMethod | false / dissect；均衡隐含显式矩阵请求 |
| preconditioner | side=none,left=[],right=[],setup=[],update=everyOuter,updateEvery=1,variableRight=false |
| storeHistory | true |
| maxJacobianBytes/maxKrylovBytes | 各 268435456（256 MiB），正有限 |
| differenceScheme/differenceCheck | auto / none |
| differenceRelativeTolerance/differenceAbsoluteTolerance | eps(workClass)^(1/4) / 0 |
| residualNoise/maxDifferenceRefinements | 0 / 4 |
| divergenceFactor/divergenceIterations | Inf（关闭额外增长检测）/ 3 |

用户显式 maxIt 原值受尊重，非空 maxIter 覆盖 maxIt；不是重新解释为外 Newton 次数。
反复增长检测仅在显式有限 divergenceFactor>1 时启用，不能证明方程无解。
未知顶层或嵌套键拒绝；selector 不区分大小写，所有配置均在本次调用内规范化。

## 预算、计数与结果

预算检查针对框架可见数组，不承诺 MATLAB native 内部工作区、分解填充或进程峰值。
数值 Jacobian 在分配 dense 或稀疏列 scratch/triplets 前检查；用户自建矩阵的已经发生
分配不在框架保证内。Krylov 按 restart、维度、类、复数可能性和历史长度估计，
`solveKrylov.maxBytes` 默认也是 256 MiB。没有统一 Array/Operator/Preconditioner 父类。

| 结果字段 | 严格含义 |
|---|---|
| converged/terminationReason/convergedId | 真实外层成功及稳定终止原因/数值代码 |
| nlIter/outerIterations | 已接受的外更新数，初始收敛为 0 |
| fNorm/scaledFNorm | 接受点物理/声明 Df 度量残差范数 |
| xNorm/scaledStepNorm | 实际接受步范数，仅诊断 |
| functionEvaluations | F/G 实际调用，包含差分和被拒试探 |
| jacobianEvaluations/jacobianRefreshes | 实际回调或差分计算 / 取得矩阵次数；常矩阵不虚增计算 |
| jvEvaluations | 所有线性模型作用，含最终 forcing 复核，不等于 F 次数 |
| preconditionerSetups/Applications | 实际 setup / 逆作用调用，含诊断 |
| innerIterations | 自有 FGMRES 精确总步；native 总数不可得为 NaN；direct 无内迭代为 0 |
| differenceSchemesUsed/empiricalJvCheckPassed | 实际使用差分方案 / 经验一致性检查结果 |
| jacobianNnz/estimatedJacobianBytes | 显式矩阵信息，不等于进程峰值 |

`krylovStats` 保留 `exitStatusId/linearRes/trueLinearRes/linearSteps/rawIterations/resVec`。
`linearSteps` 是返回点索引，不是 native 全部工作；`trueLinearRes` 保持交给线性核的
工作坐标解释。`physicalLinearResidual/workingLinearResidual/nativeRelativeResidual/
nativeResidualDefinition/attainedForcingRatio/linearModelSource` 明确量的单位和来源。
`preconditionedRelativeResidual` 只在确有左度量的路径提供，不能适用时为 NaN。
`storeHistory=false` 只保留末值和累计计数，不保留完整 rawIterations/resVec。
真实 F、线性模型残差、工作残差、预条件量、native 量不可互称“损失”。

| convergedId | terminationReason |
|---|---|
| 1 | converged |
| -1 | maxIterations |
| -2 | stagnation |
| -3 | nonfiniteTrial |
| -4 | lineSearchFailure |
| -5 | linearFailure |
| -6 | linearAccuracyLimit |
| -7 | differenceAccuracyLimit |
| -8 | divergence |
| -9 | singularJacobian（直接矩阵子问题未给出合格方向）|

协议异常保留 `mdemat:optimize:Callback/UnknownOption/Residual/ResidualShape/NumericClass/
Jacobian/ScaleShape/ScalingRange/UnrepresentablePerturbation/JacobianBudget/
PreconditionerConflict/PreconditionerCoordinates/PreconditionerSide/PreconditionerSetup/
VariablePreconditioner/MissingPreconditioner/UnsupportedArmijoSlope` 等稳定标识。
范围校验也可能产生 MATLAB 标准 validation 标识。native `iterapp` 包裹回调异常时，
线性核重新抛原 MException，保留用户错误和精度预算错误身份。

## 数学测试与测量方法

`TestRootSolvers` 验证已知固定点、微松弛假收敛反例、精确零预算、缩放、当前斜率、
末次更新和 Jacobian 基点复用。`TestNewtonKrylovContracts` 验证不足方向拒绝、绝对
forcing 限制、M1/M2 上下文、setup 快照、noise、step-halving 和 flexible-right 消费者。
`TestKrylovContracts` 覆盖八 native、complex 变化右作用、极大 rhs、错误身份、breakdown
和预算；`TestNewtonKrylov/TestNewtonKrylovRepairs` 覆盖其算法回归。

`TestOptimizeConvergence` 以解析根、谱半径和稀疏制造解为 oracle；其中
`tightMatrixFreeForcingUsesFourthOrderWithoutMaterialization` 用解析 Jacobian direct 对照，
逐轮检查严格 forcing、实际 F 计数与零 Jacobian 构造；
`binaryLinearRootRetainsItsExactlyRepresentableAnswer` 和
`complexLargeScaleDifferencesMatchAnIndependentLinearRoot` 验证二进制与复数大尺度路径。

性能比较应使用同一非线性方程、初值、真实残差和解误差门槛，分别记录 direct Newton、
解析 Jv NK、差分 Jv NK 和预条件 NK 的完整耗时、F/J/Jv 次数、预条件 setup 与作用次数。
预热、准备、重复次数与存储范围必须显式声明；某个小型工作负载的排序不能推广为普适结论。
具体方法见[性能规范](../performance.md)。

### 迭代预算的独立参考

`TestNewtonKrylov/testMaxIterationsReached` 采用第二残差 `1-x1^2`。
其正初值 first-component Newton 递推为

\[
a_{k+1}=(a_k+1/a_k)/2.
\]

从 .1 开始，两步为 5.05 与约 2.624，仍远离根；因此可独立验证 `maxIter=2` 的
非收敛终止。对于第二残差为 `1-x1` 的不同系统，精确 Newton 可以两步到根，
不能用相同的失败预期。预算、精度和终止原因应由具体方程的数学行为决定。
