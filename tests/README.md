# 运行测试

在项目根目录启动 MATLAB R2025b，然后运行：

```matlab
setupMdeMat
[results, report] = runTests;
```

默认 `required` 包含 unit、regression 和 numerical。测试类发现遇到语法或载入错误即失败，不允许因默认警告而悄悄缩减测试集。`runTests` 与构建入口使用同一测试发现和报告实现，聚焦结果不能代替完整套件。

```matlab
runTests(Suite="symbolic")   % 需要 Symbolic Math Toolbox
runTests(Suite="lowrank")    % 显式启用项目固定的 HT/TT 后端
runTests(Suite="all")        % required + 两组可选能力
```

精确参数与筛选用法见 `help runTests`。报告记录 suite、筛选表达式、发现/选择/执行集合、MATLAB 环境、已载入项目源码和文件 SHA-256。内置 `runtests` 不负责项目初始化；直接使用时先 `setupMdeMat` 并显式添加相应测试 fixture 路径。

修改类定义、切换 checkout 或验收安装包后，请使用新 MATLAB 进程：同一路径下的类字节码缓存无法只靠路径检查识别。测试器拒绝已载入的异路径项目副本，不清空用户类。缺失可选后端的隔离检查使用独立子进程，保持调用者的类与环境。

`FailOnFailure=false` 保留已完成的 `TestResult`，报告写盘错误另列于 `report.evidenceErrors`，报告状态仍为失败。严格模式保留测试根因，并附加报告错误。源码、数值、图形和文件输出失败必须保留原因，不能通过 assumption、全局关闭警告或放宽容差隐藏。


剪枝仅清理被取代的开发记录、临时诊断与发布构建；有效的数学、资源生命周期和历史数值格式回归继续保留。
当前方程分组、观察间隔与 GUI 验证进度见[执行计划](../docs/plan.md)；[早期英文工作流验收](../outputs/checks/gui-design-summary.json)保留其独立源码身份。被取代的开发试验在归档前保留源码身份和诊断，不随工具箱分发。

可选 C 核使用独立的强制门禁：在已配置编译器的全新 MATLAB 进程中运行
`buildtool nativeTest`。`tests/native` 缺少编译产物时直接失败；普通单元测试同时检验
缺少原生核时的能力错误和便携回退，不因机器没有编译器而跳过。
覆盖率通过 `buildtool test`（必需套件）或 `executeToolboxTests(...,Coverage=true)` 显式开启，
普通 `runTests` 的通过报告不能当作覆盖率报告。

最终证据分别记录完整套件、显式覆盖率、专项补测和安装检查；各报告保留实际源码身份。GUI 与算例专项执行相关回归、数值对照和独立安装检查，不能将其称为仓库全量套件或覆盖率；旧覆盖率不作为当前源码覆盖率。
不能把定向通过数与完整套件通过数相加来制造更多通过项。

`TestExperiment*` 使用 `experiments` 验证原生界面，包含同步、一次性隔离和GUI借用持久会话的各自合同。`TestExperimentRuntimeRefresh` 验证实际保存源码后的重载、缓存失效及运行身份；这些通用 MATLAB 合同在移除独立 Web 服务后继续保留。
