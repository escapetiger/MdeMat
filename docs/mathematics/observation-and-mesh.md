# 周期网格、运行计量与精度表

本文说明接口定义、数值与观察所有权以及代码对应。
最终测试和交付结论见 [开发入口](../README.md)，
不将有限回归提升为任意网格/参数的证明。

## 周期关系与持久化

设 simplex 顶点为 \(x_i\in\mathbb R^d\)，给定交替上下界和周期长度
\(L_j=b_j-a_j>0\)。当前匹配算法搜索有限平移集

\[
\mathcal S=\{k\odot L:k\in\{-1,0,1\}^d\setminus\{0\}\},\qquad
i\sim_s j\iff \|x_i+s-x_j\|_2\le\varepsilon. \tag{OM1}
\]

容差为有限正数且 \(\varepsilon<\min_jL_j/4\)；匹配对每个平移必须唯一且单射。
面配对必须来自这些顶点平移，且两个面均为边界面。设配对矩阵为 P，则

\[
P_{fg}\in\{0,1\},\qquad P=P^T,\qquad P_{ff}=0,\qquad
\sum_gP_{fg}\le1. \tag{OM2}
\]

因此 P 的非零项计入两个方向；非零项数不是无向面配对数。未匹配的边界面合法，
不因存在一个周期定义就声称任意边界都被周期配对。不同平移的顶点关系可不同；
不能用一个无标签全局顶点置换代替它们。
邻接查询 `findNeighborElements(ids,face,padding)` 使用 `"empty"/"wrap"` 拓扑参数；
方法层显式把物理周期条件转换为 wrap，数据层不据 Dirichlet 标签施加边界方程。

| 组分 | 实现 |
|---|---|
| 式 OM1、候选唯一性和式 OM2 | `common.geometry.matchPeriodicFaces`，纯函数返回 Version/Bounds/Tolerance/VertexMaps/FaceMap |
| 候选数据验证后提交 | `data.mesh.Triangulation.setPeriodicity`；`Periodicity` 只读，提交前不改变原对象 |
| 均匀生成细化网格 | `common.geometry.refineMesh`；Grid 区间二分，1/2/3 维 simplex 每层生成 \(2^d\) 个子单元 |
| 描述和认证恢复 | `common.fem.describeSpace/restoreSpace`；simplex 周期记录使用 schemaVersion 2 |
| 回归 | `TestMeshRefinementContracts`；包含直接/恢复细化等价与真实周期 DG 算子的常量/质量身份 |

新的描述保存主定义 \((a,b,\varepsilon)\) 及配对表，恢复时按原几何重新匹配并比对。
对于确定的细化规则 R、描述 D 和恢复 I，应保持

\[
\operatorname{PeriodicRelations}(R(M))=
\operatorname{PeriodicRelations}(R(I(D(M)))). \tag{OM3}
\]

相等包含对应的顶点/面身份；不能只比较面数或正体积。数值记录可以读取和查询已存邻接，
但只给配对表不足以唯一确定细化后应匹配的平移格。此时正层数细化显式报
`mdemat:geometry:refineMesh:MissingPeriodicityDefinition`；调用者可给
`periodicity=struct('Bounds',bounds,'Tolerance',tol)`，只有重现原顶点关系和面配对才认证。
层数为零直接返回原对象。数据类不调用 common，不在缺定义时静默生成非周期网格。

在常速周期输运的离散检验中，设 A 是质量归一化 DG 算子，c 是常数函数的系数，
\(\ell^TU=\int u_h\,dx\)。被检验的不变量是

\[
Ac=0,\qquad \ell^TA=0. \tag{OM4}
\]

第一式是常量保持，第二式是总质量守恒；两者不同，单纯 P 的对称性不能代替数值通量检验。

## 进度、ETA 与时间范围

本次运行片段的初始接受时间为 \(t_s\)，当前接受时间为 \(t_a\)，目标为 \(t_f\)。
对于 \(t_f>t_s\)，报告采用

\[
p=\min(1,\max(0,(t_a-t_s)/(t_f-t_s))),\qquad
\widehat T_{\rm remaining}=\frac{1-p}{p}\,\tau_{\rm advance}. \tag{OM5}
\]

只有 \(p>0\) 且已经开始 Integration 时才定义 ETA。\(\tau_{\rm advance}\) 为从首次
Integration 到当前通知的 wall time，包含此后控制/观察成本，不是纯 kernel 秒数。
恢复运行重新确定 \(t_s\)；此前运行耗时不计入本片段。稳态求解的时间百分比与 ETA 为 NaN，
不推测内部迭代数；零时长运行在终态完成时报告 p=1、ETA=0。

`utils.analyze.progressTracker` 管理调用者声明的互斥阶段；`custom.execution.runtimeReport` 适配数值控制器的阶段集合与身份。在终态报告中

\[
\tau_{\rm wall}=\sum_{s\in\mathrm{StageSeconds}}\tau_s. \tag{OM6}
\]

所有外层成本各计一次，显示/回调/采样计入 Reporting；最后摘要生成成本也计入返回的报告。
`KernelTimers` 是阶段内部的测量，可能与它们重叠，不能再相加到式 OM6。
`runConvergence` 保存各实际 solve 的独立运行报告，另记评估、细化和整个研究的 wall time；
无解析参考时需要的额外层也必须存在，不能用最后一层 Timer 代替整个研究。

这里的 `custom.execution.runConvergence` 按实际 `SpatialState.refine` 进行空间／相空间细化，保留该方法族的物理采样与 exact/interlevel 合同；它不自动隔离时间误差，也不因为名称通用就成为联合时空研究。一般 case 研究由 `common.execution.Study` 调度，`common.execution.accuracyStudy` 负责明确尺度轴、误差表及控制指标，见[研究接口](../examples.md)。

`run` 第二输出和 `converge` 第三输出均为普通值，不携带完整 State。
`compute(...,runtime=struct(...))` 显式开启同一报告路径，默认空配置不创建观察器/输出/采样。
数值失败抛出原异常并保留 `LastRunReport` 的 FAILED、错误身份、最后接受时间及计数；
观察回调/流故障单独记录并停用故障渠道。失败报告不等于对任意用户钩子的全局事务回滚。

终态 `finish` 只提交一次：后续调用返回同一份报告，不替换第一个状态、异常身份或时间；
终态后继续提交阶段或接受步显式报错。`PARTIAL` 表示有界调用成功返回但尚未到目标时间，
保留实际进度，不能自动改成 100%。`compute` 默认从初始时间重新初始化；`resume=true`
才在重建模型装配后恢复已接受的 State 和 ODE 历史。本段报告的原点取实际恢复时间。

瞬态 `run` 先提交 `postStep` 的数值接受时间，再采样和渲染；致命绘图错误会令运行报告
FAILED，但已接受的数值状态、时钟和接受步数仍一致。跨层收敛研究还有独立 study scope，
分析和细化回调不能重入同一 Scheme 或替换其配置/观察绑定。`LastStudyReport` 保存已完成
的各层、实际 solve 数、失败阶段和原异常，不能以最后一次单层报告冒充整个研究完成。

自动 checkpoint 只在已接受边界写出，不为观察需求改变数值步长。`CheckpointSchedule`
区分请求、已写、恢复时有意跳过和错过的时间；恢复段不重写已有起点 checkpoint。
图像名含接受步身份和帧下标，重采样仍不会伪造内部 ODE 阶段历史。

`saveStudyState` 保存科学身份和 State 数值快照；`loadStudyState(expectedTime=...)` 检查保存的 `history.time` 末尾标签。State 的运行期 `AcceptedTime` 访问器不进入该快照，因此该标签检查不能单独认证任意手动 State 的积分器时钟。真实继续积分使用完整 checkpoint／continuation 的实际时间 owner 和方法历史验证，不能用一个诊断标签代替它们。

## 采样内存

若可用采样时刻集合为 J，观测值是当前原生 MATLAB 进程字节数 \(m_j\)，则

\[
\mathrm{SampledMaxBytes}=\max_{j\in J}m_j. \tag{OM7}
\]

没有可用样本时该值为 NaN。StartBytes 只表示起点的第一次采样；起点不可用时保持 NaN，
并置 StartAvailable=false。后来首次可用样本另记 FirstAvailableBytes 和
FirstAvailableElapsedSeconds，不能冒充起点内存。EndBytes 是终态最近采样；
终态不可用时 EndBytes 可为 NaN，历史可用最大值仍单独保留。SampleCount 仅计可用样本，
起/终点强制采样，正常接受边界
按独立 MemoryInterval 检查；输出的 UpdateInterval 不改变内存采样节流。
式 OM7 不是连续时间真实峰值，也不是单任务净分配；报告明确 `PeakMeasured=false`。
平台/接口不可用保留原因，不能用 WSL 启动器 RSS 或 handle 的 whos 大小代替。

## 精度身份与精确恢复

对严格递减尺度 h 和非负误差 E，观测阶为

\[
q_i=\frac{\log(E_i/E_{i+1})}{\log(h_i/h_{i+1})}. \tag{OM8}
\]

任一相关误差为零时阶为 NaN、Defined=false；Defined=true 也不替代独立 Finite 标志。
表的首行没有前一层，两个标志均为 false。`convergenceRates/summarizeConvergence`
计算这些量，`utils.analyze.convergenceTables` 将逐行标志保存在 UserData.RateStatus。
误差范数与 exact/interlevel 区别见 [assessment.md](assessment.md)。

`utils.io.writeTables` 将支持的每列原类型、完整形状、值和标准表属性转换为普通值记录；
CSV 只是可读视图。UserData 和显式 metadata 保留字段、分量、每层实际选择、参考和比较身份。
`readTables` 先验证 manifest 的文件成员、字节数及 SHA-256，再通过固定 schema 构造 native table。
因此恢复不依赖 CSV 的浮点显示精度、类型推断或缺失值文本，也不执行保存的任意类构造。

支持数值/逻辑/char/string/文本 cell 列，包括支持范围内的复数、稀疏和非标量列形状；
对象列、自定义表属性及非普通元数据显式拒绝。全部载荷暂存和预检完成后逐文件提交，
完成 manifest 最后提交。部分失败报告已写文件；完成清单不表示目录级文件系统事务。
空 outputDirectory 的研究入口不触发表格、图像或 checkpoint 写出。

## 普通研究参数和科学复用

研究入口仅使用扁平的具名 `options`。相邻 JSON 提供默认数据，个人
`configFile` 和显式选项依次覆盖；GUI 编辑器从同一份 native 声明生成控件。
物理模型回调仍属于对应 problem 或 Scheme，数据文件不执行代码。有限规模测试
提供明确的网格、时间和扫描输入；不使用隐藏预设替换用户选择。

`custom.execution.saveStudyState` 保存普通 State 数值记录和调用方显式提供的科学身份。
`custom.execution.loadStudyState(...,identity=expected,expectedTime=t,spacePolicy="prototype")`
检查状态种类、物理参数、空间、身份和已接受时间，再绑定调用方提供的回调。
跨空间参考必须显式选 `spacePolicy="any"`；这不会跳过物理参数和科学身份检查。
没有科学身份的记录标记 UNVERIFIED；要求科学复用时默认
拒绝缺失身份，只有显式 `legacyPolicy="parameters-only"` 才允许带明确标签的记录导入。
回调源码不序列化，也不能因回调字段名相同就声称科学实现已认证。
