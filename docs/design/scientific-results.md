# GUI 科学结果与按需重构

内测版本保持 **1.0.0**。GUI 的结果入口围绕实际误差、解变量和物理诊断组织；算法的
接受态、checkpoint、缓存和源码清单各有自己的用途，不再自动展开为用户报告。
GUI 与直接调用使用同一个求解器和同一份接受数值，显示策略不修改求解网格或时间步。

## 结果与图像

`application.experiment.resultPresentation` 生成轻量选择记录，
`resultViewData` 才重构用户当前选择的变量；`resultFrame` 传输普通数值数据和几何身份。
最终独立绘图与实时图复用同一条采样和渲染路径。每个视图对应一个独立 Figure；
不为浏览全部方向而预先构造所有方向的空间样本。

| 问题 | 可选择的实际结果 |
|---|---|
| ODE | 已接受的各状态分量轨迹；二维系统的相轨迹；保存参考时的逐时刻误差；半离散热方程的节点解及两种参考误差 |
| 椭圆、抛物、一般守恒律 | 保存的解、通量、梯度等实际字段及全部物理分量 |
| 离散速度镜面输运 | 加权总密度、每一个保存的速度分支；没有“三分量”截断 |
| 辐射输运 | 物理角积分密度、每一个原生角度／参数节点处的强度切片 |
| Hermite 等离子体 | 密度、电场、势函数和原生速度节点处的分布切片 |
| AP Hermite 等离子体 | 密度、电场扰动、势函数扰动和分布切片；明确物理缩放 |

分量、物理量及其数组路径组成稳定的视图身份，增加一个结果表不会改变原变量的选择。
`DefaultViews` 优先列密度和主要物理变量；所有有效分支仍可按需选择。三维图使用真实
空间坐标，可在独立 Figure 中旋转观察；高维分布不自动伪装成三维图。

有限元显示保留每个单元自己的端点、迹和连通性，不跨 DG 界面平均。FDM 的节点、
单元中心和周期端点仍按保存的实际布局解释。显示预算只限制重构和图形资源；无法完整
保留所选网格时明确报告预算不足，不悄悄丢弃单元。
有限元与实际命令行入口共用首选采样数，每轴 `max(4,degree+2)`，预算不足时才降级；不将任意高阶场
固定画成每轴三个点。接受时刻读取已声明的数值边界或已绑定的数值时钟，诊断
`History.time` 只作后备；相图先保留真实时间，再用状态分量作为横纵坐标。

`DisplayResolution` 是普通数值展示元数据，可保留实际逐轴采样数；它不属于 State 或
checkpoint。等轴预算采用能容纳的最大完整张量网格，非等轴请求保留各轴含义，全部
单元端点／独立迹始终保留。误差积分及求解矩阵不使用这份展示计划。

CLI、实时和后处理使用同一 `plotStyle`、`curveStyle` 和轴样式函数。独立 Figure 通过
appdata 明确持有绘图 owner；按钮回调丢弃返回值或清除局部变量不会释放仍显示的图。
关闭／删除图窗或显式删除 owner 释放对应资源，不修改调用者的全局绘图默认值。

参考包 `Data.References`／`Details.References` 仅含普通值：`Id`、`TargetViewId`、`Label`、
`Kind`、`Time`、真实 `Samples` 或 `X/Y` 和少量曲线属性。一维与数值同轴；多维参考作为独立视图。
`analytic`、`semidiscrete`、`numerical`、`quadrature` 等来源不混称精确解。参考可以使用与数值不同的坐标，
不能把误差求积点上的 `Exact` 数组贴到显示节点，也不能跨不同接受时刻比较。

`captureReferenceFrame` 只在真实执行 scope 内，按所选物理视图调用原生产者注册的可信 supplier。
普通 `resultViewData`／`resultFrame` 和 portable codec 不执行模型回调；多维数值预览不会顺便抽取未显示的参考。
最终／partial 在执行边界保存有界普通参考和 `Details.AcceptedTime`，这是观察标签而非可推进的时钟。
State 的运行时 TimeSource 仍不进入快照，恢复后也不从参考或旧 History 推测数字时刻。
supplier 不进入结果；默认实时工作帧不进入结果。明确 timeNodes 捕获才在 Details.DisplayFrames 存留有界普通帧，
全部方向不自动展开，已计算的细参考不保留第二个大型 State 缓存。

运行控制传递同一个 `ReferencePointBudget`，使实时、生产者收尾和 partial 保存使用用户选择的显示预算。
独立 CLI 没有该执行设置时仍默认 12000；预算不足明确说明，不丢网格、截取部分物理域或更改误差精度。

实时比较可以使用 `ResultPlot.setScaleMode("expand")`，累积实际帧的纵轴／色域并集；
衰减保持范围，整体平移只向外扩展，不隐藏后续极值。新变量／几何重置，时间横轴始终随真轨迹扩展。
后端默认 `"auto"` 保留 CLI 原生范围行为，GUI 提供明确切换，不增加额外刷新或改变值。

## 方向与物理量的数学合同

离散速度模型的系数为 \(U\in\mathbb C^{n_g\times n_v}\)，保存的正测度为 \(w_r\)。

\[
\rho_h(x)=\sum_r w_r f_{h,r}(x)
          =\sum_i (Uw)_i\phi_i(x).
\]

密度先形成一个空间系数 `U*w` 再采样，不构造全部方向的空间值，也不把权重归一化成
方向平均。此变换仅用于明确保存速度与测度的标量空间，不能套用于向量元的内在分量。

辐射宏观未知量保存矩而非谱系数。固定一个原生角向坐标 \(v\) 时，

\[
f_h(x,v)=\Phi_x(x)^T
 \left[U\,W_L M_L^{-T}\Phi_L(v)
       +G\,W_R\Phi_R(v)\right].
\]

代码调用实际谱空间的 `solveMoments`、`eval` 和加权和空间的 `evalRhs`，先收缩角向自由度，
再采样一个空间场；不把 `U(:,1)` 或陈旧的重构缓存 `F` 冒充角积分密度。密度仍调用
`MacroMicroState.density`，采用各个 summand 自己的物理测度。角度切片标识的是原生
参数坐标，未必是 Cartesian 速度分量；离散角节点不构成未采样角度的精度证书。
当模式数不大于空间自由度数时，先对稀疏单位系数／权重对角作用求一个角向向量，再作
空间矩阵向量乘；反之直接收缩原系数，避免把较小的 `ng×nv` 工作量扩大为 `nv²`。
两种路径都调用实际数值空间的方法，不跨调用缓存依赖可变空间的重构算子；速度和峰值
内存是否改善需要以相同输入的基准为准。

普通 Hermite 状态按其真实基计算 \(f_h=\sum_kD_{h,k}\psi_k(v)\)。AP 状态使用

\[
f_h=\sqrt{\rho_\infty}\sum_kD_{h,k}\psi_k(v),\qquad
E_{\rm pert}=\sqrt{T_0}\sqrt{\rho_\infty}\,Q_h,\qquad
P_{\rm pert}=T_0\Psi_h/\sqrt{\rho_\infty}.
\]

这些乘积和商在物理采样值上计算，不对有限元系数直接逐项相乘。AP 图标题明确说明
“扰动”，不把缩放未知量 \(Q,\Psi\) 或未包含的背景场误称为总场。

## 误差精度与报告

`scientificTables` 优先保留精度、边界、物理诊断、方向说明及实际 benchmark 的测量表。
表的精确值、单位、列描述和数学元数据保持原样；配置、内部计数等资料仍在显式原始结果中。

误差曲线优先使用表中显式 `PlotXAxis`；否则按研究的 `Mode`／`RateAxis` 选择 `H` 或
`Dt`，并识别实际 `TimeStep`、`nx`，旧表可使用实际 `Scale`。
比较时刻固定时，不再把它误用作空间精度横轴。具有数值横轴的曲线对相同表中的不同
`Method`、`Solver`、`Boundary` 或 `Case` 分组独立，不跨组连线。`Dofs`、`Level`、权重、步数等不会仅因
是数值列就自动生成“科学曲线”；精度阶仍可在原表中检查。

默认报告 `scientificReport` 是普通值记录，保留：

- 问题、实验、实际网格、终止状态和最后接受时刻；
- 原误差表、少量物理诊断及真实测量的耗时、阶段和内存采样；
- 紧凑的源码起止身份、是否一致和实际改变的文件；
- 实际参数及错误标识和消息。

内存最大值保持“采样最大值”的原语义，不称为真实峰值。默认报告不附带 checkpoint、
系数缓存、算法对象树、回调或完整源码索引。要检查精确系数、离散空间和原始记录时，
使用显式“原始接受结果 MAT”导出；该数据不承诺可以继续积分。

状态类位于 `custom.execution`。原始结果导入仅为三个旧 State 全名提供固定受信映射，
不保留旧命名空间代理，也不按记录中的任意类名调用构造器。

## 验证

误差图读取实际误差数据，不依赖图窗返回变量是否被保存。ODE 收敛表的 `TimeStep`
是实际步长；同组曲线使用它而不是行号。生产者可用 `ErrorColumns` 明确声明 `D_all`、
`Psi`、`Q` 等已有字段的差异／误差含义，并用 `PlotXAxis` 与 `PlotScale` 声明实际坐标。
`ValueColumns` 用于模态 L2 范数等已定义物理量；范数和自由流大小估计不会因此被改称误差。
模态尾部图的 `PlotRows` 保留原表中明确选择的行，原始表及被排除的平衡模态仍然可查看。

没有真实数值横轴的最终误差表按 `Method`、`Boundary` 等实际类别比较，类别位置和标签
保持原表顺序；这些位置不是时间步或网格尺度，不能据此推断收敛率。所有有限误差恰为
零时，对数纵轴无定义，图像改用线性纵轴并明确说明，原零值保持不变，不用 epsilon
伪造正误差。没有有限评估值的误差表组不产生空图，表和失败信息继续保留。

Prothero–Robinson 逐时刻误差使用生产者在真实接受时刻保存的参考数组，实时与终态
使用同一个方法身份；最终误差、打印分析和工作精度图复用该数组的末值，不能拿名义目标
时刻的精确解比较尚未到达该时刻的接受值。
`Tables.FinalError.Properties.UserData.TargetTime` 与 `AcceptedTimes` 分别记录目标与各方法
实际接受时刻，`Details.exactFinal` 仍表示名义目标值。
半离散热方程分别提供相对连续精确解和相对 `expm(T*L)*u0` 的
节点绝对误差；后者只比较实际半离散系统的时间演化，二者不能混淆。没有保存参考值的
Van der Pol 等问题不会被自动赋予误差曲线；绘图既不执行任意参考回调，也不重新求解。

GUI 和命令行共享默认闭单元显示采样 `max(4,p+2)`。结果中普通数值元数据
`Details.DisplayResolution` 优先指定采样数，旧式 `Visualization.DisplayResolution` struct
作为后备；标量或每个参考方向一个整数均保留其原义，张量单元允许 `[3,5]` 这样的
各向异性采样，单纯形使用最大计数控制细分。超过显示预算时只减少单元内部采样，保留
每个单元及独立的端点迹，不改变积分节点、误差范数或原始解系数。

[TestScientificResults](../../tests/unit/TestScientificResults.m) 使用独立物理比较检查固定比较
时刻下的精度横轴、方法分组、四个速度和非归一化权重、带耦合 Gram 的宏微角向重构、
Hermite/AP 的分布与势函数缩放，以及报告和固定导入边界。
既有 DG 独立迹、FDM 布局和六个问题族的精确 portable round-trip 测试继续保留。
[TestErrorPlotContracts](../../tests/unit/TestErrorPlotContracts.m) 检查真实步长、类别标签、
声明的等离子体差异、尾部范数、零值和失败行，以及逐时刻／逐节点参考的精确对应。

## 显式观察节点的报告

`Details.FrameCaptureReport`／`ObservationReport.Visualization.NodeCapture` 记录科学观察计划而非新的积分历史。
`scientificReport.DisplayCapture` 使用显式白名单，只保留 requested/actual times、pass/method、未到达节点、计数和
存留限制。Frames、callback、内部对象、未知字段不进入科学摘要；记录与时间向量按明确上限裁成预览，并报告
`SummaryTruncated`／`TruncatedFields`。完整节点 packet 仍属于显式原始结果导出。

`CapturedFrames` 的回看／导出只读普通值。每个 packet 的 Data.Time 与 Capture.AcceptedTime 一致；
RequestedTimes 只解释观察意图。未到达请求不能因为最终绘制而变成“已捕获”，终帧也不补造未完成的科学时间。
