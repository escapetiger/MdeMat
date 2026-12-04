# MdeMat

**MdeMat 1.0.0** 是面向 MATLAB R2025b 的科学计算工具箱，提供有限差分、有限元、谱方法、线性与非线性求解、时间积分、低秩计算及动理学应用。项目处于内测阶段，版本固定为 `1.0.0`；复现时同时保留源码和安装包 SHA。

## MATLAB 图形实验室

源码根目录先执行 `setupMdeMat`，安装版直接打开：

```matlab
app = mdemat.experiments();
% app.close()  % 在接受边界停止并释放本界面资源
```

默认是 MATLAB GUI，不需要 Python、浏览器或 Parallel Computing Toolbox。先选择类别和具体数学问题，查看方程与参数样例，再进入实验页选择研究流程、算法、网格和物理参数。同一问题的单次求解、精度研究和边界测试归在一起，各流程保留自己的真实入口和默认值。同一GUI顺序复用一个专用MATLAB进程；计算保持原有方法对象和接受态，不占用界面线程。

英文工作台先按方程、维数和研究类别选择，再进入 Workflow → Settings → Results，按 General、Algorithm、Physics、Study、Display 和 Advanced 分类设置，以中性色、青绿和朱红保持清晰层次。实时解图使用独立 Figure，支持流畅预览或显式时间节点存留、回看与导出；`plotInterval` 提供固定观察间隔，`plotTimes` 提供指定节点，界面显示有效模拟区间；两者与命令行共用观察计划，报告区分请求、观察与接受支持时刻；可切换物理变量、方向和观察平面，复用已有图元。默认结果聚焦误差精度、物理解和必要守恒诊断，报告保留真实耗时及内存采样；完整原始数值通过高级 MAT 显式导出。显示预算不截断计算结果，支持接受态停止及部分结果。保存源码时保留用户编辑；共享实现改变后通过新会话应用。

使用流程、变量／方向选择、科学输出、性能设置和停止边界见 [GUI 指南](docs/experiments.md)。

算例全部使用一套具名 `options`。入口旁的 `<entry>.options.json` 提供 CLI／GUI 共用默认值；`configFile` 可载入个人 JSON 或 OPTION-only 文本，命令行参数或 GUI 直接编辑值具有最终优先级，显式默认值与 `[]` 不会被误判为省略。**Reset** 恢复当前文件／默认值的继承，保存默认数据后工作台会同步更新。有限选项使用下拉或多选控件，普通算例不再提供快速验证模式。**Export options** 导出可复用的纯参数预设；**Save session** 保存工作台选项、线程与显示设置。数据文件不执行 MATLAB 代码，具体流程见 [参数指南](toolbox/doc/Configuration.m)。

本轮实施与验证进度见[计划](docs/plan.md)。[上一轮验收](outputs/checks/gui-speed-summary.json)保留独立源码身份，历史性能结论与较慢样本见[测量说明](docs/performance.md)。此前[工作台验收](outputs/checks/workbench-redesign-summary.json)、[统一参数验收](outputs/checks/unified-options-summary.json)及其[对照测量](outputs/checks/unified-options-performance.json)保留各自独立源码身份。

## 数值研究

命令行与 GUI 使用同一套问题和算法。通过真实工具箱根目录添加所选问题目录，适用于源码与安装版：

```matlab
root = mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples','elliptic'));
r = ellipticStudy(experiment="space", meshType="unstructured", method="h1");
r.Tables.Accuracy

addpath(fullfile(root,'examples','parabolic'));
s = diffusionStudy(experiment="space");
t = diffusionStudy(experiment="time");
j = diffusionStudy(experiment="joint", couplingExponent=1);
b = diffusionStudy(experiment="boundary", dimension=2);

addpath(fullfile(root,'examples','hyperbolic'));
h = manufacturedBurgersStudy(experiment="boundary");
```

研究按空间／时间或联合精度、边界、物理 benchmark 和性能测量组织。空间研究检查时间污染，时间研究固定半离散系统，联合阶只解释指定细化路径。执行完成与科学验收是不同结论，见[研究指南](docs/examples.md)和[逐入口清单](docs/examples.csv)。

数值入口统一返回问题身份、`State`、`Solution`、`Tables`、`Report`、`Manifest`、`Visualization` 和 `Details`。默认不绘图、不写文件；显式 `outputDirectory` 才自动导出研究数据，`overwrite=true` 才覆盖。结构／非结构网格与实际算法能力、误差测度和参考范围均保留原数学合同。

一般椭圆／容量扩散、Burgers／耦合守恒律、DoC-LDG、Poisson、热方程以及 plasma/radiation 的具体研究位于各问题目录。纯方法、几何和有限元族验证不混入应用列表；短 API 与阶段派生教程放在 [toolbox/doc](toolbox/doc/Contents.m)。第三方 Ganapol 参考保留在源码 `third_party/ganapol`，不作为用户应用或安装版算例。

## 数值库与扩展

```matlab
problem = struct('Mass',speye(2),'Linear',diag([-1,-2]));
integrator = mdemat.common.ode.BeIntegrator();
[u,report] = integrator.solve(problem,[1;2],[0,1],dt=0.01);
```

普通 ODE 求解 $M(t)u'=f(t,u)$；守恒乘积质量方程显式使用 $q=Mu$ 变换，残差 DAE 使用 `common.dae`。接受解、时间、缓存和方法历史由实际算法对象维护。

项目分为 `utils`、`data`、`internal`、`common`、`custom`、`application` 六层。算法保留方法族和具体算法类，专用算法可以继承具体方法、修改真实数学阶段；独立数学运算使用简单函数。自定义研究可复用 `common.execution.Study` 和 `accuracyStudy`。

[文档入口](docs/README.md) · [架构](docs/architecture.md) · [开发规范](docs/standards.md) · [数学与代码定位](docs/mathematics/README.md) · [阶段扩展](toolbox/doc/ProjectMethodExtensions.m)

## 测试与安装包

```matlab
runTests                     % 必需数学与生命周期测试
runTests(Suite="all")         % 含显式可选能力测试
buildtool analyzer
buildtool nativeTest         % 已配置 C 编译器时验证原生差分核
buildtool package            % 打包，拒绝覆盖已有产物
```

安装包包含运行代码、资源、用户指南、问题入口和必要许可证。源码测试 fixture、构建脚本、开发记录和参考论文不进入用户应用分发。本轮实施与验证进度见[计划](docs/plan.md)；[上一轮验收](outputs/checks/gui-speed-summary.json)保留独立源码身份，构建方式见[说明](buildUtilities/README.md)。

第三方 HT/TT 后端需要显式启用，见[低秩接口](docs/low-rank.md)。可选有限差分 C 核及 MATLAB 对照方式见[原生核指南](docs/native-acceleration.md)。性能结果按实际测量范围和环境解释，不把工作台总耗时当作纯算法速度，也不把采样内存最大值当作真实进程峰值。
