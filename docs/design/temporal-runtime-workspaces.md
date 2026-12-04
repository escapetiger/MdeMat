# 时间方法的本地数值工作帧

`common.dae.structured.ConstrainedIntegrator` 与
`common.splitting.SeparableIntegrator` 的 `captureWorkspace` / `restoreWorkspace`
用于同一 MATLAB 进程中一次求解阶段失败后的数值回滚。帧含实际 `Owner` 引用和
精确类型，不能用作值文件、替代构造函数或跨实例恢复。

运行时工作帧与文件 checkpoint 有不同合同。专用 Scheme 可以自己维护 State 的
系数，仅借用时间方法的 `Time`，而不使用 `U0`。这种合法执行路径允许在完成
若干步后捕获空历史槽。持久化 `snapshot` / `restore` 仍要求完成接受边界和
完整的已使用历史；其验证器与格式独立定义。运行时回滚不调用文件 codec。

ConstrainedIntegrator 明确保存：Time、已接受步长、U0、MLhs/MRhs、非线性容差与
迭代上限、SolveReports、LinearPolicy、实际线性方法的工作帧，以及声明的临时
阶段求解器和求值时刻。pending-policy struct 按值保留；实际 LinearSolver 调用
自己的 runtime API，恢复同一实例的分解、选项和诊断，不重构方法或清空缓存。

各方法族明确声明额外数据，不枚举所有属性：

| 方法族 | protected 工作帧 hook 保存的数据 |
|---|---|
| BDF | alpha、beta；BDF3 额外保存 Startup |
| 显式 RK / DIRK | A、b、c、K、实际 AugmentSolver 工作帧 |
| IMEX RK | AI、bI、AE、bE、c、KI、KE、实际 AugmentSolver 工作帧 |
| 专用派生方法 | 在自己的 `captureMethodWorkspace` / `restoreMethodWorkspace` 中叠加所拥有的数值缓存 |

ImplicitStageSolver 只恢复声明槽原先的值或借入引用；例如内置 Hermite 力阶段
求解器是具有只读数值定义的值类。框架不反射应用对象，也不保证撤销借入 handle
内部、回调闭包、文件、图形资源等外部副作用。

SeparableIntegrator 递归调用实际 factor 的 runtime API。factor 容器与所有外层
Owner/类型/帧结构先验证；若更深的第二个子帧恢复失败，已触及的早先 factor 与
其线性缓存恢复到这次 restore 调用之前。回调 factor 的定义按值保留，其外部
副作用不属于这个合同。需要捕获可变数学状态的实际 factor 必须拥有自己的
runtime capture/restore，不能静默退化为文件 checkpoint。

两个父类的捕获、恢复及 setTimeStep、add、advance 等已有时间／历史执行入口受
运行时重入 guard 保护，guard 通过
onCleanup 在异常退出时释放。内部恢复与回滚使用私有已声明字段路径，不经由
公共重入入口。专用 hook 可以改变真实数值阶段，父类仍维护所有者与提交边界。

验证包括 `TestObservationExecution` 的不等步长 clock-only Scheme、文件历史
完整性保持、实际线性分解恢复、RK/IMEX/BDF 配置、嵌套分裂的坏后续子帧原子性、
owner 亲和性与 protected hook 重入。验证报告须保留失败原因和实际运行结果。
