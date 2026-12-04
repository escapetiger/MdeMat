# MdeMat 文档

MdeMat 1.0.0 以当前接口、数学定义和实际验收组织文档。

| 内容 | 入口 |
|---|---|
| 类别导航、源码同步、算法选择、解图与报告导出 | [MATLAB GUI 实验室](experiments.md)、[可调用教程](../toolbox/doc/ExperimentWindow.m) |
| 空间／时间／联合精度、边界与 benchmark | [研究指南](examples.md)、[逐入口清单](examples.csv) |
| 当前工作及实际验收 | [计划与验证进度](plan.md)、[上一轮独立验收](../outputs/checks/gui-speed-summary.json) |
| 六层职责、依赖与数值所有权 | [架构](architecture.md) |
| 命名、继承、缓存、生命周期与验证规范 | [开发规范](standards.md) |
| 方程、数组布局及数学实现定位 | [数学说明](mathematics/README.md) |
| 元族、物理 dual 与实际有限元方法 | [基础元](design/fem-elements.md)、[方法对象](design/fem-method-objects.md) |
| 完整应用求解器的数学阶段 | [应用方法](design/application-methods.md) |
| 非均匀 Grid、保守特征转移与方法阶段 | [SLDG 设计](design/sldg-nonuniform.md) |
| 离散速度闭合、镜面边界、总质量与真实算法阶段 | [反射输运设计](design/specular-transport.md) |
| 网格与独立 Figure | [网格及渲染](mesh-and-rendering.md) |
| 数值回滚与观察资源 | [时间工作帧](design/temporal-runtime-workspaces.md)、[进度监测](design/progress-monitor.md) |
| 低秩矩阵与可选 HT/TT 后端 | [低秩接口](low-rank.md) |
| 可重复测量与解释范围 | [性能测量规范](performance.md)、[独立专项测量与源码身份](performance-audit.md) |
| 可选 MEX、编译与回退 | [原生核指南](native-acceleration.md)、[API 教程](../toolbox/doc/NativeAcceleration.m) |
| GUI 进程、帧、缓存与资源生命周期 | [原生 GUI 设计](design/gui-runtime.md) |
| 物理解、方向切片、精度曲线与精简报告 | [科学结果设计](design/scientific-results.md) |
| 数学测试与安装包 | [测试说明](../tests/README.md)、[构建说明](../buildUtilities/README.md) |

应用入口位于 [toolbox/examples](../toolbox/examples)，只按 ODE、椭圆、双曲、抛物、等离子体和辐射输运组织。三个综合制造解研究入口为 [ellipticStudy](../toolbox/examples/elliptic/ellipticStudy.m)、[diffusionStudy](../toolbox/examples/parabolic/diffusionStudy.m) 和 [manufacturedBurgersStudy](../toolbox/examples/hyperbolic/manufacturedBurgersStudy.m)；统一 Poisson、输运和热方程研究及其余流程见[完整清单](examples.csv)。

此前[工作台验收](../outputs/checks/workbench-redesign-summary.json)、
[绘图一致性验收](../outputs/checks/plot-parity-summary.json)和
[GUI 与科学结果验收](../outputs/checks/gui-scientific-summary.json)保留各自独立源码身份。

源码与安装包均含 [toolbox/doc 用户说明](../toolbox/doc/README.md)和短 API 教程，教程不替代应用计算主体。纯方法／几何／有限元族的验证展示不列入应用界面；Ganapol 的适配参考在源码 [third_party/ganapol](../third_party/ganapol)，不作为安装用户应用分发。参考论文位于 `references/`，不随工具箱发布。
