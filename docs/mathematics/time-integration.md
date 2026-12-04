# 普通常微分、残差 DAE 与受约束时间工作区

## 普通 ODE 与守恒变量：不同的方程接口

新代码通过 `mdemat.common.ode` 中的具体方法（如 `BeIntegrator`、`Exrk4Integrator`、`Sdirk3Integrator`）求解

\[
M(t)\dot u=f(t,u),\qquad M(t)\text{ 非奇异}.
\]

`problem.Rhs(t,u)` 表示非线性右端；可显式组合 `Linear`、`Source` 及隐式/显式分裂。
`Mass` 是矩阵或只接收 t 的函数，缺省为单位质量。系数第一轴、其余轴为字段，共享同一质量及线性算子，
不靠展开 Kronecker 矩阵实现多字段。`method.solve(problem,u0,[t0,tf],dt=h)`
经 `common.execution.evolve` 组织接受步骤；`method.initialize/advance` 管理接受态，
`method.applySubflow` 计算不提交的候选。`ode.solve/step` 是构造具体方法的便利入口；
需要覆写阶段时应直接传递实际方法对象，不能只保存其方法名或系数表。
普通 ODE 不接受代数块、奇异质量或隐藏的两时转移，不把 M(t) 自动解释为乘积导数。

守恒积方程需要显式变量变换：

\[
\frac{d}{dt}(M(t)u)=f(t,u),\qquad q=M(t)u,\qquad
\dot q=f(t,M(t)^{-1}q).
\]

`[qProblem,q0,readout]=mdemat.common.ode.conservedProblem(problem,u0,t0)`
生成 q 的普通 ODE 和 `readout(t,q)`；先用 `ode.solve` 推进 q，再读取 u。
该坐标变换要求质量可逆；线性作用按 `L*(M\q)` 计算，不构造稠密逆。
它与 M(t)udot=f 的区别由乘积求导确定，不能以一个隐含开关切换方程。

## 时间方法的所有权与可扩展阶段

普通 ODE、残差 DAE 与乘积质量工作区各自保留独立的方法族和具体算法。
其公共入口负责接受态一致性；算法的真实阶段、右端及左端装配仍由 `protected` 方法提供，
专用算法可以继承实际具体方法并重写这些阶段，不需要转换为方法名或统一的算法开关。
结构化工作区的公共 `step` 只封闭事务边界，具体公式为各方法族的 `computeStep`；
普通 ODE 和残差 DAE 仍由各自的 `step/stage` 钩子实现公式。
`solve` 以及数学阶段没有整体封闭。

接受普通 ODE/残差 DAE 的候选之前，所有者检验原始数组轴、有限值、精度、
`Accepted=true`、标量 `InnerReport` 和由原接受端点构成的历史。
内部矩阵求解可展开字段轴，返回公共候选时必须恢复原轴。
允许 single 接受态显式提升为 double，同时提升归所有者管理的历史，丢弃精度已不匹配的可重建缓存；
拒绝 double 降级为 single。结构化乘积质量工作区保持初值精度，要求调用方在求解前显式统一精度。
拒绝或异常发生时不发布新的状态、时刻、历史或接受步数。

结构化 `step` 和 `applySubflow` 中的回调不能重新进入同一时间所有者，
也不能调用 reset、修改接受历史、系数配置或回调时刻。
失败恢复的是实际方法对象、阶段缓存和实际线性求解器的本地工作区，
不会通过新建一个同名方法取代实际子类。外借回调及外部资源的副作用仍由其所有者管理。
构造函数只初始化自身已经定义的数据，不提前虚调用尚未完成构造的叶类 `reset`。

`U0/MLhs/MRhs/Solver/SolveReports`、阶段缓存和 tableau 对外只读，专用阶段保留受保护访问。
一般 tableau 通过 `configureCoefficients(struct(...))` 一次配置完整字段：它检查轴及三角性，
不宣称任意用户表已满足某阶的阶条件或稳定性。
运行时求解器通过 `bindStageSolvers` 显式绑定；完成态文件恢复通过 `installCompletedState`
检验历史、质量数据和接受时刻后安装。checkpoint 的固定数据语法不携带矩阵分解缓存，
本地 `captureWorkspace/restoreWorkspace` 则属于实际对象的回滚协议，二者不能互换。
候选子流组成的 splitting 对象没有独立接受时钟，读取接受历史或设置宏步长时抛出
`mdemat:splitting:NoAcceptedWorkspace`，不能伪造时刻或空历史。

## 残差 DAE 与一致初值

`mdemat.common.dae.solve/step` 处理

\[
R(t,y,\dot y)=0.
\]

`problem.Residual(t,y,ydot)` 给出残差；
`dae.solve(problem,y0,ydot0,[t0,tf],dt=h,method="be")` 要求初值已经一致。
需要调整初值时，先显式调用
`[y0,ydot0,info]=dae.consistentInitial(problem,t0,yGuess,ydotGuess,fixedState=...,fixedDerivative=...)`。
掩码中 true 固定、false 待求，待求标量总数须等于残差方程数；不根据质量数值秩猜测代数变量。
满足给定残差不证明隐藏约束、高指标适用性或一般阶数。
结构化增广约束另有 `dae.solveConstrained`；各入口的认证方法与残差尺度仍由实际数学问题限定。
`common.execution.solve/evolve` 只负责准备、接受、观察和释放，不决定方程类型。

## common.dae.structured.ConstrainedIntegrator 工作区（T1–T13）

以下 T1–T13 定位现有 `mdemat.common.dae.structured.ConstrainedIntegrator` 及其具体方法、
`common.splitting.SeparableIntegrator` 分裂工作区和 `common.dae.structured.integrateLinear`。
它们表达守恒质量、增广约束和多步历史，与上节普通 ODE 方程不同。
Euler 框架下常质量问题为

$$
M\dot U=L(U,t)U+F(U,t)+S(U,t),\qquad U\in\mathbb K^N,\quad\mathbb K=\mathbb R\text{ 或 }\mathbb C. \tag{T1}
$$

`M=[]` 表示单位矩阵，其他空项表示零；`L/F/S` 可为常值或按实际签名接收 `U`、`(U,t)`、`(U,tTarget,tHistory)` 的回调。`evalOp` 只分派参数，不额外计算空间离散或修改物理量。单参数回调接收状态 U，不能用它隐式表示仅时间函数。两个时刻回调的第一时刻为当前目标/阶段时刻，第二为该步历史起点。

对于确知与状态无关的系数，可显式提供普通值
`struct('timeFunction',@(t) coefficient(t))`。它只允许一个 `timeFunction` 字段，
值必须为单个函数句柄，返回非空有限数值/逻辑系数，维数仍由相应算子槽检验；缺省零项直接用 `[]`。
该回调每次只接收当前阶段目标时刻 `tTarget`，不接收状态或历史起点。
这适用于 `L/S/P/A/B/C` 的时间系数；`F` 槽仍声明非线性贡献，`M` 保留独立的质量/转移协议。
隐式阶段因此可直接解已明确声明线性的系数系统，而不是对时间函数反复进行 Newton/Jv 求值。
普通函数句柄仍具有潜在状态依赖，完整执行原非线性残差路径；不按 `nargin` 或函数中是否使用参数来猜测线性。
封装和回调属于本次显式输入，不进入数值 checkpoint，恢复时仍由调用方重新绑定。

单时刻 `M(t)` 对应守恒积方程

$$
\frac{d}{dt}\bigl(M(t)U(t)\bigr)=R(U,t). \tag{T1a}
$$

每个阶段先按自己的时刻求 $M(t_i)U_i$，再以该阶段状态和时刻评估右端；$R=0$ 保持的是 $M(t)U(t)$。若模型原本为 $M(t)\dot U=R$，调用方必须把 $\dot M(t)U$ 加入 T1a 的右端，不能直接复用而忽略乘积求导。半拉格朗日转移必须显式由 `mdemat.custom.sldg.transferEquation(transfer)` 声明，不能直接把二参数函数句柄作为质量传入。构造函数的输入 `transfer(to,from)` 仍返回两个输出 `[lift,T]`，表示 `T*Uold+lift`；第一个时刻为目标，第二个为历史。返回普通记录含 `Type="mdemat.transferredEquation"`、`Mass`、`History`、`Validate`：`Mass(t)` 是同一时刻的左质量，`History(to,from)` **单输出**为 `cell{lift,T}`，`Validate(method,terms)` 校验既有方法/反馈认证范围。工作区通过该显式记录的数值作用形成阶段左端与历史右端；raw 两时 M 被拒绝，原 `mdemat:ode:UnsupportedTransferCoupling` 限制不放宽。

常质量 DIRK 的数学定位是

$$
M U_i=M U_n+h\sum_{j<i}a_{ij}R_j+h a_{ii}R(U_i,t_i),\quad
M U_{n+1}=M U_n+h\sum_i b_i R_i. \tag{T2}
$$

`DirkIntegrator.A/b/c` 存储表，`stage/setLhs/setRhs` 构造阶段系统。BE 是单阶段全隐式；隐式中点、SDIRK2/3/4、ESDIRK3 具有各自表。BE/DIRK 的 `F` 与依赖当前状态的 `L/S/P` 在当前阶段隐式求解，随后 DIRK 的阶段斜率包含 `LU+F+S+P*lambda` 全部项。`ConstrainedIntegrator.implicitResidual/solveImplicitStage` 调用无跨求解残留的 `common.optimize.solveNewtonKrylov`，并独立复算代数残差。初始、Newton 和最终门使用同一冻结行尺度；`SolveReports` 同时保留原始残差和无量纲残差，具体定义见下文。`NonlinearStatistics` 保留每次 Newton 的残差历史、停止状态，以及内部 Krylov 的 flag/相对残差/迭代数/残差向量，失败抛出 `mdemat:ode:NonlinearStageFailed`，不会返回未收敛的阶段。`NonlinearTolerance` 必须为有限正实标量，`NonlinearMaxIterations` 必须为有限正整数；live 赋值和恢复都校验。非线性路径直接使用实际残差，历史状态作为初猜，不再要求被丢弃的冻结线性预测器可逆。代数残差仍不是统一物理误差界。

IMEX 将 $R_I=LU$、$R_E=F+S$ 分开：

$$
M U_i=M U_n+h\sum_{j<i}a^I_{ij}R_{I,j}
+h\sum_{j<i}a^E_{ij}R_{E,j}+h a^I_{ii}L_iU_i. \tag{T3}
$$

`ImexrkIntegrator.AI/AE/bI/bE/c` 与 `Ars111/222/443Integrator` 对应 T3；其 `F/S` 显式处理，`L` 是隐式算子；状态相关 `L(U,t)` 在候选状态重新求值，不能因变量名称 linear 将其冻结。ARS 的显式初始阶段计入 `c/AE/bE`，隐式表 `AI/bI` 少一个阶段；内部第 `i` 个隐式阶段对应 `c(i+1)`，不能用 `c(i)` 评估非自治系数。显式 RK 家族包括 FE、中点、`HeunIntegrator` 的 Ralston RK2、SSPRK2/3、经典 RK4，其全部右端项显式处理。SSPRK2 是显式梯形表 c=[0,1]、b=[1/2,1/2]，与 Ralston 表不同，数值身份与记录 tag 分别声明。

BDF 使用历史质量/转移后的数值量：

$$
M_{n+1}U_{n+1}=-\sum_{j=1}^{k}\alpha_j\mathcal T_{n+1,n+1-j}(U_{n+1-j})
+h\beta\,[L(U_{n+1})U_{n+1}+F(U_{n+1},t_{n+1})+S(U_{n+1},t_{n+1})]. \tag{T7}
$$

单时刻质量下 $\mathcal T$ 是对应历史时刻的 `M(tHistory)*UHistory`；显式两时转移记录下是 `transfer*UHistory+boundary`。`BdfIntegrator.setRhs/stage` 与 `Bdf2/3Integrator.setCoefficients` 实现 T7。BDF2 使用 BE 启动；BDF3 默认 `Startup="sdirk3"` 用匹配三阶的前两步初值，随后采用三步公式。`Startup="legacy"` 表示 BE/BDF2 启动，该固定步长策略通常只给全局二阶，不能因后续三步公式三阶就宣称整体三阶。公开 `F` 为当前状态的隐式项，连同状态相关 `L/S/P` 做完整非线性残差求解；BDF3 的两种启动也传递同一个 `F`。`TestBdfNonlinear` 以独立非线性衰减、变质量制造解、增广约束及显式重建后的轨迹验证二/三阶和历史。质量回调每次按真实时间评估，固定步长不代表质量矩阵不变。

带约束的等离子体阶段使用微分–代数系统

$$
M\dot U=LU+P\Lambda+F+S,\qquad A U+B\Lambda=C, \tag{T4}
$$

对应阶段矩阵

$$
\begin{bmatrix}M-h a_{ii}L&-h a_{ii}P\\A&B\end{bmatrix}
\begin{bmatrix}U_i\\\Lambda_i\end{bmatrix}
=\begin{bmatrix}R_i\\C_i\end{bmatrix}. \tag{T5}
$$

其中 $M,L\in\mathbb K^{N\times N}$，$P\in\mathbb K^{N\times N_c}$，$A\in\mathbb K^{N_c\times N}$，$B\in\mathbb K^{N_c\times N_c}$，$C\in\mathbb K^{N_c}$。`BeIntegrator`、`DirkIntegrator`、`ImexrkIntegrator` 和 `BdfIntegrator` 的 `setLhs` 构造相同的增广块结构：微分主块为 $H_i=M_i-\theta_i L_i$，右上块为 $-\theta_i P_i$；BE 取 $\theta_i=h$，DIRK 取 $h a_{ii}$，IMEX 取 $h a^I_{ii}$，BDF 取 $h\beta$。右端仍分别由各方法的阶段或历史公式形成。

这些路径共同调用受保护的 `ConstrainedIntegrator.assembleAugmentedMatrix(blocks)`。当实际主块 $H_i$ 为稀疏矩阵时，该方法向 `common.linalg.block` 显式请求 `Storage="sparse"`；普通满存储的约束行、列或 $B$ 不改变整个阶段的稀疏策略。主块为满存储时保持原自动策略。该选择只改变表示，不改变 T5 的系数、约束、阶段权重或右端。块的类型、轴和容量检查仍在全局矩阵构造前完成；具体预算和分解缓存身份见 [线性与非线性方程](linear-and-nonlinear-solves.md)。`TestOdeSparseAugmentation` 用独立稳态、约束消元后的标量 RK/BDF 方程、复数约束和容量边界检查这条路径；`TestOdeStorageCache` 验证相同方程由满存储切换到稀疏存储时实际缓存也随之重建。

一般 RK 通过 `AugmentSolver` 在末步恢复约束；当 c(end)=1 且最终权重等于最后阶段行，DIRK 直接采用最后完整增广阶段。IMEX 同时满足显式和隐式的这一恒等式时也直接采用最后阶段。这是 stiff accuracy 的代数恒等式，不需要再次单独反解 B，因此能保留每个完整阶段可解的 B=0 系统；不据此宣称所有 DAE 都可解。`LinearSolver` 只解装配后的代数方程，物理约束不属于其职责。

省略 `M` 时单位质量只补在 $N$ 个微分变量上，不能把乘子也当作带质量的状态。显式 RK 由当前阶段的 $AU+B\Lambda=C$ 恢复乘子，要求该恢复子问题可解；这里的回归覆盖可逆 $B$ 的 index-1 约束，不宣称一般高指数 DAE 的阶数或稳定性。

`LieTrotterIntegrator` 顺序组合子流；`StrangIntegrator` 为两算子提供

$$
\Phi_h^{\mathrm{Strang}}=\Phi_{h/2}^{(1)}\circ\Phi_h^{(2)}\circ\Phi_{h/2}^{(1)}. \tag{T6}
$$

二阶结论要求足够光滑的子问题及相应精度的子步；若中间使用一阶非对称 BE 近似，不能只因外层叫 Strang 就宣称整体二阶。`common.splitting.SeparableIntegrator` 保存有序 Factors；父与因素分别拥有普通 Time 值，完整宏步后再协调提交。时间相关子流的前半步从 t 开始，后半步从 t+h/2 开始，中间整步从 t 开始；有效半步不提前提交 accepted 宏步时间。

历史 `U0` 是 `NStages × NSteps` 的 cell：行表示阶段，列表示时间历史。`update` 推进方法历史，`add` 写入当前系数，`advance` 提交已准备 Time。`MolScheme.precompute` 只在 `[Time.Now, Time.Next]` 的非零区间准备观测插值，取 `U0{1,historyIndex}`，按显式 blockLayout 或物理重建回调恢复观测字段。当前 struct 字段顺序不是演化布局。分裂在构造时递归检查全部后代的 handle 身份，因子必须为无共享节点的所有权树；advance 在任何提交前检查所有后代准备时钟一致。临时 add 写入的每个叶因子完整 U0 在正常返回和异常退出均恢复，不能把因子一的历史复制给所有因子。此保证不涵盖用户回调的任意外部副作用。`TestSolverContracts.observationHistoryUsesTimeIntervalAndPackedOffsets` 覆盖这些契约。

标准验收应分别检验已知标量/矩阵解的时间收敛、刚性极限、约束残差和变步长历史；应用回归不能替代这些公共积分器验收。Hermite 电场子步另用独立完整三角线性系统校验，见 [plasma.md](plasma.md)。

独立执行入口 `mdemat.common.dae.structured.integrateLinear` 接受初始系数、工作区及显式 `mass/linear/source`；可选存储轨迹与 `maxSteps` 中断。完成步边界的checkpoint由实际structured叶或splitting owner的snapshot/restore组合安全数值codec，保留阶段×历史U0、质量数据、BDF/RK系数、接受时间与步长、非线性设置和递归因子。workspace 保存精确算法身份、方程形式和数值 schema；线性策略与具体方法的记录独立分层。auto缺A时保留待选策略，运行时得到真实A才选择。回调/分解仅记录运行角色，使用调用方提供的匹配可信对象重新绑定，不保存可执行代码。completed-step不接受阶段或半个split，缓存重建且物理模型由调用方提供。历史槽、系数轴、通用tableau的有限性与三角结构在使用和恢复时均验证。

大稀疏系数的有限性检查直接归约为一个布尔值：`evalOp` 对显式 `timeFunction` 返回值、`restoreIntegrator.numericTree` 对历史和质量数组使用 `allfinite`。这保留隐式零、非零元素的实部/虚部以及原错误标识的含义，避免在这些入口显式构造与稀疏矩阵同轴的 `isfinite` 满逻辑数组。此改动不扩大回调支持协议，也不改变 checkpoint 字段或数值类；`TestSparseOperatorValidation` 分别验证稀疏时间系数、质量记录恢复和非有限污染的拒绝。

`TestOdeScientific` 对所有具体时间方法分别做非自治强制收敛，另验证非线性隐式方程、IMEX 加性非线性强制、变化质量守恒积、非交换算子的 Lie/Strang 阶数、增广约束和 SLDG 流入；`TestEvolutionInterfaces/TestIntegratorPersistence` 比较连续执行与中断恢复的完整轨迹、BDF历史和递归 split 状态。这些验收直接比较独立精确解或矩阵指数，不以实现自己的输出作为参考。

`TestOdeScientific.allUnsplitMethodsRespectSemiLagrangianStageAndHistoryTransfers` 还对全部十七种非 split 方法验证显式两时转移记录的阶段质量与历史作用：仿射行波 $u(t,x)=1+2(x-at)$ 在正/负速度下同时穿越单元和 Dirichlet 边界，所有阶段和多步历史均须组合正确的转移与流入载荷。这里没有把 split 子流包装成通用半拉格朗日质量模型。


### 工作区方法、时间与转移的支持边界

`common.ode.methodCatalog()`与`common.dae.structured.methodCatalog()`分别描述各自真实方法族，残差DAE另有明确受支持集合。有限工厂只在构造边界选择；Lie/Strang由`common.splitting.createIntegrator`构造，叶工厂不反向构造split。普通/残差方法通过initialize/solve建立接受态，structured构造器接受final或[initial,final]并保持原有工作区合同。`common.execution.timeData/prepareTime/commitTime`是纯数值时钟操作；公式子步的正h与圆整后可表示的epoch分别维护。

| 协议 | 当前支持 | 独立限制 |
|---|---|---|
| 常质量或单时刻 M(t) 的守恒积 | 全部具体方法及合法通用表 | 阶取决于实际表、右端正则性、步长和阶段代数解精度；不是时间误差控制器 |
| 二时刻纯转移/流入 lift | 全部非 split 方法 | 允许数值零的 L/F/S/P 和没有微分反馈的独立代数恢复。非空 A/B/C 本身不触发拒绝 |
| 二时刻转移与非零微分反馈 | 认证 FE、BE、ARS111 的一阶耦合，含完全相同的通用 tableau | 高阶阶段缓存没有 transported-stage 推导，抛 `mdemat:ode:UnsupportedTransferCoupling`；不能静默输出低阶答案，回调也不能因抽样恰好为零就视为恒零 |
| 一般 RK 代数恢复 | B 子问题可解 | 非线性 A/B/C 直接求约束残差，不要求冻结初猜的 B 可逆 |
| stiffly accurate 增广 RK | 每个阶段完整系统可解，最终行与权重一致 | 直接返回最后完整阶段；显式首阶段或不一致初值仍可能不适用 |
| 未分裂 BDF2/BDF3 | 有完整有效历史，完整增广系统可解 | 变步系数有限不代表任意步比稳定；默认 BDF3 启动复用配置的线性策略 |
| Lie/Strang 内置因子 | 一致单步算法和无别名所有权树 | 多步 BDF 不是 h/2 单步流，默认拒绝；用户可给显式认证 custom fn 覆盖，独立 BDF 不受影响 |

一阶转移耦合并未因高阶反例而移除。对常线性生成元 A 的准确传输与反应 B，FE 的更新矩阵为 exp(hA)+hB；BE/ARS111 的隐式反应更新为 (I-hB)^{-1}exp(hA)。二者均为 I+h(A+B)+O(h²)，即使 A、B 不交换仍一致一阶。`TestTransferFirstOrder` 分别用标量解析解和非交换矩阵 expm((A+B)T) 做时间加密；它不把一阶认证扩张为所有高阶组合。

自定义分裂 `fn(factor,options)` 接收有效 `dt`、`startTime` 和 `endTime`。宏接受时钟在子步求值期间不改变。
分裂的回调在叶方法进入数值步之前分派，因此其适配器可以去掉 `fn/startTime/endTime` 元数据，
再调用该叶方法的公开 `step`，为叶方法建立一次独立的数值事务。
直接调用 `structured.step(fn=...)` 则已进入该方法自身的数值事务：`fn` 可以返回一个独立候选公式，
但不能递归调用同一所有者的公开 `step` 或修改其接受态。
需要包装、观察或微调原公式时，继承实际具体方法并覆写 `protected computeStep/stage`，
由受保护的父方法调用继续原公式；不增加绕过数值验收的公开 native delegate。
`examples/ode/+methodexamples/LoggedBeIntegrator` 与 `stageInheritanceExample` 演示这一扩展路径，
包括 Strang 因子的真实子流时刻，保留原 BE 响应及其分裂组合。

BDF 权重在无量纲节点上构造。设当前步 h、历史节点 xi_j=(t_(n+1-j)-t_(n+1))/h，导数权满足

$$
\sum_{j=0}^{p}a_j\xi_j^k=\delta_{k1},\qquad
\alpha_j=a_j/a_0,\quad\beta=1/a_0. \tag{T9}
$$

实现先用最大近期步归一化，再形成小阶 Lagrange 导数权，不平方或立方有量纲 dt。若步比导致历史节点不能分辨或系数不能有限表示，则准确拒绝；这与任意变步的零稳定性是两回事。`TestCommonOdeRepairs` 的独立回归覆盖极小/极大时间单位、B=0 启动、奇异预测器、坏历史、别名/失败恢复、回调端点和纯转移对照。

### 工作区隐式阶段的冻结方程尺度

令 packed 状态为 $z=(u,\lambda)$，实际隐式阶段的残差为

$$
R_d(z)=Mu-b-\gamma\{L(z)u+F(z)+S(z)+P(z)\lambda\},\qquad
R_c(z)=A(z)u+B(z)\lambda-C(z). \tag{T10}
$$

这里 $b$ 已含该方法的阶段、质量历史及两时刻转移/流入数据，不能重新以当前质量代替它。
BE 的 $\gamma=h$，DIRK 的 $\gamma=ha_{ii}$，IMEX 的 $\gamma=ha^I_{ii}$，
BDF 的 $\gamma=h\beta$；它不是统一取 h。时刻和状态回调仍按原协议评估。

`implicitResidual` 在初猜 $z_0$ 的同一次求值中返回残差和行尺度所需的实际项。
记 $\mu(v)=\max(|\operatorname{Re}v|,|\operatorname{Im}v|)$ 为逐分量量级，
$\rho_i(Q)=\max_j\mu(Q_{ij})$ 为系数行量级。微分行尺度是以下量的逐行最大值：

$$
s_{d,i}=\max\left\{
\mu(Mu_0)_i,\mu(b)_i,
\mu(\gamma L_0u_0)_i,\mu(\gamma F_0)_i,
\mu(\gamma S_0)_i,\mu(\gamma P_0\lambda_0)_i,
\rho_i(M),|\gamma|\rho_i(L_0),|\gamma|\rho_i(P_0)
\right\}. \tag{T11}
$$

不存在的项略去。系数行提供初始未知量为零时的单位状态参考；不要求或构造质量逆。
约束行独立使用

$$
s_{c,i}=\max\left\{
\mu(A_0u_0)_i,\mu(B_0\lambda_0)_i,\mu(C_0)_i,
\rho_i(A_0),\rho_i(B_0)
\right\}. \tag{T12}
$$

纯代数 `multiplierResidual/recoverMultipliers` 也只采用 T12，不借用微分质量或阶段系数。
实/虚分量量级避免有限复数因欧氏模长溢出而无法形成尺度；稀疏系数只展开行归约向量，
不为尺度构造稠密物理矩阵。该参考依赖未知量的现有系数单位，不宣称任意变量换元下不变。

在每次求解开始前冻结 $s=(s_d,s_c)$。非零方程没有 `max(1,...)` 的有量纲下限。
同一方程乘以非零实数时，残差及参考尺度同倍变化；在相关浮点项可分辨、可表示的范围内，
无量纲门因此不受该计量单位变化影响。
若初始某行所有参考均为零，内部只用 1 作为除法占位，并标记该行；最终该行必须仍为**精确零残差**，
不能以无来源的单位一尺度接受后来激活的非零方程。非有限或不合法的尺度准确拒绝。

记实际除法尺度 $\widehat s_i=s_i$（$s_i>0$），初始零参考行取 $\widehat s_i=1$。
初始检查、传给 `common.optimize.solveNewtonKrylov` 的 `residualScale` 与最终独立复算共同采用

$$
\left\|\operatorname{diag}(\widehat s)^{-1}R(z)\right\|_2
\leq\texttt{NonlinearTolerance}. \tag{T13}
$$

Newton 仍求原始方程的根；它不把阶段方程改成新的物理模型。最终门还要求状态有限、上述无量纲
范数有限，以及初始零参考行的残差精确为零。初始已通过时不启动 Newton，但仍独立复算最终残差。
这些门控制当前代数解，不估计时间局部误差、稳定性区域或 PDE 全局误差。

每个 `SolveReports` 条目保留 `Converged/ResidualNorm/Tolerance/Iterations/NonlinearStatistics`，
并新增以下普通数值字段：

| 字段 | 含义 |
| --- | --- |
| `ScaledResidualNorm` | 最终复算的 T13 左端；实际接受指标 |
| `ScaledTolerance` | 本阶段使用的 `NonlinearTolerance` |
| `ResidualScale` | 冻结行尺度；初始零参考行的占位为 1 |
| `InitiallyUnscaledRows` | 初始没有可推导尺度、最终必须保持零残差的行 |
| `ResidualNorm` | 未缩放残差的系数欧氏范数，仅保留物理诊断口径 |
| `Tolerance` | `NonlinearTolerance*max(ResidualScale)` 的显示参考；不替代 T13 |

`NonlinearStatistics` 继续保留公共求根器的迭代、历史和 Krylov 诊断，
不能将其内部工作残差、原始物理范数与最终无量纲阶段门混称。
冻结尺度不额外调用物理回调，不新增公开 Context/StageSetup，也不改变质量/时间历史或 checkpoint 固定语法。

`TestStructuredEvolutionUnits` 使用独立等价方程、微分/代数行尺度和恢复问题检查上述合同。

## 低秩时间演化的误差含义

`evolveAdaptive` 是固定时间步的 **rank-adaptive Euler**，压缩容差只控制每步表示变化，不是局部时间误差或全局 PDE 误差。报告分开保留 `CompressionDiscardedNorms`、`MomentCorrectionNorms`、`CompressionToleranceMet` 与 `RankLimitReached`；`RepresentationChangeBounds` 是前两项之和，容差标志只针对压缩本身。`storeHistory=false` 仅存最后样本和全程聚合标志；`maxSteps` 限制实际接受步数，未到终点的 `Completed` 为 false。默认仍保存原有完整轨迹。

`evolveFixedRank` 是一阶 K–S–L projector splitting，子流采用 RK4 不使整体变为四阶。它也支持显式 `maxSteps`，报告不宣称时间误差估计。两个入口验证 RHS 的原始轴和度量身份；守恒修正不自动保证正性、AP 或刚性稳定性。

## 指数积分的整函数

公共 `expseq(Z,n)` 返回 $\phi_0$ 到 $\phi_n$：

$$
\phi_k(Z)=\sum_{j=0}^{\infty}\frac{Z^j}{(j+k)!},\qquad
\phi_k(Z)=\frac1{(k-1)!}\int_0^1e^{(1-s)Z}s^{k-1}\,ds\quad(k\ge1). \tag{T8}
$$

零矩阵有 $\phi_k(0)=I/k!$，奇异或幂零矩阵也有唯一整函数值；递推式 $Z\phi_{k+1}=\phi_k-I/k!$ 在核空间上不唯一，不能用奇异线性求解替代定义。实现对小范数自适应求和，其余情况计算上三角增广矩阵指数的首块行：对角首块为 $Z$，相邻上对角块为 $I$，其余块为零。该首行正是 $[e^Z,\phi_1(Z),\ldots,\phi_n(Z)]$。输出为稠密矩阵，增广维数为 $(n+1)\dim Z$；大规模问题应另选矩阵函数作用算法，当前接口没有宣称稀疏存储复杂度。此构造不使用求逆递推。

`TestPhiFunctions` 以零/大范数幂零矩阵的有限解析级数、复标量积分、奇异及非正规矩阵的独立变常数积分验证 T8；同时检查 single/sparse 输入、标量负无穷刚性极限，以及非整数/非有限阶数和未定义矩阵值的拒绝。

矩阵无关差分 Jacobian 在小残差区间可能遇到浮点舍入，GMRES 可报告停滞或 `tooSmallTolerance` 警告；这类内部诊断保留在上述统计中，不被屏蔽，也不会自动放宽验收阈值。阶段最终是否接受仍由重新计算的完整非线性方程残差决定，内部线性迭代 flag 不能单独证明阶段成功或失败。

`krylovStats.rawIterations` 保留 MATLAB 原始计数。GMRES 的 `linearSteps` 为返回迭代点的 $(outer-1)restart+inner$（零步情况为零），其它方法保留原标量迭代数；这与完整残差轨迹覆盖的总工作量应分别解读，失败时返回的可能是较早的最佳迭代点。计数约定见 [MathWorks GMRES 文档](https://www.mathworks.com/help/matlab/ref/gmres.html)，`TestNewtonDiagnostics` 以重启 GMRES 的独立成功求解/残差轨迹验证。

## 线性阶段的消去误差与验收

普通 ODE 的隐式线性阶段满足 $MY=b+a(LY+s)$。物理残差仍为
$r=MY-b-a(LY+s)$，最终验收使用候选 $Y$ 的逐分量后向误差尺度：

$$
\sigma=|M||Y|+|b|+|a|\bigl(|L||Y|+|s|\bigr),\qquad
\|r./\sigma\|_2\le\texttt{NonlinearTolerance}. \tag{T9}
$$

每个已存在 RHS 项的幅值在同一次求值中计入，不重复调用时变模型。
先将矩阵点积求和再取绝对值，会将正交模态中的近零分量错误判断为相对 O(1) 残差；
同样不能用很大的初猜给最终小解制造宽松尺度。零分母行仍要求真实残差严格为零，
默认容差仍为 `1e-11`，没有加入与单位无关的常量地板。

有限复数的模可能超出浮点范围；实现使用实虚分量最大幅值，并将正尺度运算的溢出封顶到 `realmax`。
两者均不大于精确的正分母，因而只使验收更严格，不允许 `r/Inf` 自动成为零；NaN 仍失败。
非线性 Newton 的原冻结残差尺度保持不变。旧的单输出 `rhs` 派生阶段也继续使用其原验收合同；
新的可选第二输出用于提供求和前幅值，基类不会绕开实际覆写阶段。
`TestLinearStageBackwardError` 独立检查高度缩放的对称半负定算子、近零模态、极端复单位及单输出扩展；
原有虚假阶段、小单位、复非全纯和回滚测试继续保留。
