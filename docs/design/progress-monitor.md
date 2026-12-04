# 进度监测的实际对象与阶段扩展

`utils.analyze.ProgressMonitor` 是有持续状态的观测所有者。它只保存已报告的接受点、独占阶段耗时、内存样本和观察异常；数值解与权威推进时钟仍由数值方法维护。数组误差、计时测量、内存读取和文本格式化继续使用现有独立函数。

`custom.execution.RunProgressMonitor` 继承该具体类，只为同一份统计添加 Scheme/Integrator 值标签。`progressTracker(...)` 与 `runtimeReport(...)` 便利构造返回这些实际对象，不再创建或复制闭包中的另一套运行状态。

| 层次 | 职责 |
|---|---|
| sealed 公共操作 | `phase`、`accepted`、`bindTime`、`bindRun`、`finish`、`snapshot`、`reset`；校验、重入防护与提交一致性 |
| protected 实际阶段 | `readClock`、`sampleMemory`、`writeProgress`、`decorateReport` |
| 独立函数 | `memorySnapshot`、`reportProgress`、`progressSettings`；不另建资源管理体系 |

专用监测器可以继承 `ProgressMonitor` 或 `RunProgressMonitor`，例如替换 `sampleMemory` 的采样来源或 `writeProgress` 的输出目的地。采样仍须返回标量 `Available/Bytes/Reason` 记录；报告装饰可以增加元数据和 Schema，不能改写接受计数、数值时间及已累计统计。父构造器不会调用这些虚阶段，避免提前读取子类参数。

公共执行入口的唯一 `runtime` 参数接受设置 struct 或实际监测对象。后者直接进入运行路径，保留动态类型和配置；驱动仅通过 `bindRun` 绑定运行的阶段名称与区间。对象须为未使用状态；再次运行前显式 `reset`，不允许驱动悄悄清空调用方统计。构造时明确声明的区间必须与执行区间一致；初始化后 `bindTime` 可以在未接受任何步骤时确认相同端点，不能改写冲突声明。`interval()` 读取完整端点或尚未知的空值。

`settings()` 只返回供最终文本格式化使用的值设置，省去可能捕获运行对象的 Callback 闭包；实际对象仍调用自己的原始观察回调。它不用于复制或重建监测器。`runtimeReport` 对实际 RunProgressMonitor 的绑定在验证后受控添加控制器标签；一般 ProgressMonitor 仍保留自身报告装饰，不被强制重构成控制器类型。

一次更新先验证时钟、计数和时间，再发布观察值。采样、打印及用户观察回调失败与数值提交分离；回调可以读取快照，但不能重入修改正在通知的监测器。第一次终止报告冻结，重复 `finish` 返回相同值。读取快照或修改返回的 struct 不改写内部统计。

图形工作台还可以使用 `scope = mdemat.utils.analyze.observeProgress(callback)` 在当前 MATLAB 进程被动接收已有监测器的值快照。销毁 `scope` 即解除订阅，保留原有 Callback 和监测器动态类型；Level=0 仍可被动观察。监听遵守已有 UpdateInterval 节流，回调成本计入 Reporting。失效回调只禁用自身并登记 ObservationErrors，嵌套发布不递归分发。该工具不建立监测器、不拥有计算、不提供停止异常协议；应用层的独占运行由 ExperimentRun 管理；停止通过可选的 `common.execution.RunControl` 作用域在真实接受边界处理，不从该被动监听中抛异常。

阶段耗时满足同一观测区间的独占归约：

\[
T_{\mathrm{elapsed}}=\sum_{p\in\mathcal P}T_p,
\]

其中采样、打印和回调成本计入 `Reporting`，不重复记入数值阶段。`Memory.SampledMaxBytes` 是当前 MATLAB 进程已采样值的最大值，不是峰值或任务独占内存。确定性时钟验证、采样节流、失败恢复、实际派生调度与外部对象复用见 `tests/unit/TestProgressMonitorStages.m`；原运行报告回归保持原精度与行为断言。可执行使用指南见 [RuntimeReports](../../toolbox/doc/RuntimeReports.m)。

## 工作台控制与观察的边界

`RunControl` 的 `Snapshot/Time/Boundary` 只记录最后一个真实 accepted、solved 或 case 成果；`CurrentBoundary` 描述当前停处，新 prepared 事件不改写上一接受解。驱动完成终态观察和资源释放后处理专用 Stopped 控制转移，Study 只汇总已完成案例。该机制不成为第二个积分器、不抢占原生内核，也不把显示失败解释为数值失败。

工作台的 `ObservationReport` 记录终止原因、接受时刻、已完成／计划案例、阶段和内存样本；`exportReport` 输出值记录，`exportTables` 保留原始精确表。报告中的当前停处与最后接受身份分开解释；部分结果与完整运行、历史成功分别标识。实际用户流程见[图形指南](../experiments.md)。
