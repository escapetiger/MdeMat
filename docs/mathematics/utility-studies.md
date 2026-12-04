# ODE 研究与几何、角向开发验证

本页区分实际应用研究和纯数学验证 fixture。ODE 问题位于 `toolbox/examples/ode`，半离散热方程位于 `examples/parabolic`；几何、稳定域、阶段继承和纯角向表示验证位于源码 `tests/helpers/methodDemos`，不列入应用 GUI，也不作为安装版应用入口。

## ODE 与半离散时间研究

Prothero–Robinson 问题为

\[
u'=\lambda(u-\phi(t))+\phi'(t),\qquad \phi(t)=e^{-t},\quad u(0)=1.
\]

`protheroRobinsonExample` 比较实际时间方法；`protheroRobinsonConvergenceStudy` 用明确递减步长序列研究时间误差。Van der Pol 采用

\[
u_1'=u_2,\qquad u_2'=\mu(1-u_1^2)u_2-u_1.
\]

其终端范数只是动力学诊断，不能当作误差估计或经过认证的极限环半径。各例的 `methods` 参数选择实际保留的方法短名，默认空数组保留原方法组合；允许值和显隐／分裂组成见工作台或入口帮助，不引入新的统一求解器名称。

| 应用入口 | 公开具名选项 |
|---|---|
| `protheroRobinsonExample` | `finalTime`、`implicitStep`、`explicitStep`、`imexStep`、`splittingStep` |
| `protheroRobinsonConvergenceStudy` | `finalTime`、`implicitSteps`、`explicitSteps`、`imexSteps`、`splittingSteps` |
| `vanDerPolExample` | `mu`、`finalTime`、`implicitStep`、`explicitStep`、`imexStep` |
| `heatEquationExample` | `interiorPoints`、`finalTime`、`implicitStep`、`explicitStep`、`imexStep` |

步长扫描必须是有限、正、互异且严格递减的向量。轨迹标签取实际接受时间，目标终点不是名义步长整数倍时，最后一步按实际终点截断，不能将未接受的请求时刻写成结果。

`heatEquationExample` 的空间差分是问题组成部分，能选择真实结构／非结构网格；它不是没有空间语义的纯 ODE。时间比较在给定半离散系统上进行，空间误差不自动成为时间误差证据。例如：

```matlab
root = mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples','parabolic'));
r = heatEquationExample(meshType="unstructured", ...
    interiorPoints=8,finalTime=.0043,implicitStep=.002, ...
    explicitStep=.0005,imexStep=.002, ...
    plot=true,verbose=false,outputDirectory="results/heat");
tables = mdemat.utils.io.readTables(r.Manifest.ManifestFile);
```

应用保留统一外层结果，科学数组和实际解析参数在 `Details`、测量表在 `Tables`、显式输出身份在 `Manifest`。所有参数来自同一套具名 options；相邻 JSON 默认数据可以被 `configFile` 的个人数据和显式参数依次覆盖，`Details.Options` 保存来源与身份。`plot=false` 不画图，`verbose=false` 关闭常规文字，空输出目录不创建研究文件。所有数值控制直接生效，不提供短程预设；这些入口不接受任意内部模型键。

## 几何与方法 fixture

[几何 fixture](../../tests/helpers/methodDemos/geometry) 保留图、可分离图和三角化诊断。它们分别调整真实顶点数量、球面采样、张量积存储规模、剖分分辨率或 DistMesh 特征长度；规则与扰动剖分不是可以互换的有限元单元族。图的表示、绘制和拓扑定义以 `data.mesh.Graph`、`SeparableGraph`、`Triangulation` 及 `common.geometry` 的实际库接口为准。

纯图诊断没有 PDE 空间误差，`MeshType=notApplicable`；DistMesh 几何生成固定使用非结构网格。DistMesh 原实现需要图形工作区，源码 fixture 的隐藏／短程路径只创建并清理自己拥有的临时工作区，同时恢复调用方路径、随机数和当前图窗。已有用户图窗不应被关闭。

[稳定域 fixture](../../tests/helpers/methodDemos/ode/stabilityRegionExample.m) 的有限网格只是稳定函数诊断，不是 A 稳定性证明。[阶段继承 fixture](../../tests/helpers/methodDemos/ode/stageInheritanceExample.m) 测候选单步响应，其最终时间须覆盖全部请求的单步区间；候选单步误差不是全局收敛阶。分裂回调接收真实 `startTime`／`endTime`，转发至具体因子前去除本层元数据，不能伪造因子时刻。

面向使用者的实际阶段派生教程在 [MethodExtensions](../../toolbox/doc/MethodExtensions.m) 和 [ProjectMethodExtensions](../../toolbox/doc/ProjectMethodExtensions.m)，辅助子类随 doc 放置。它们讲解如何继承真实算法阶段，不进入应用问题目录。

## 角向表示 fixture 的数学范围

[angularApproximationStudy](../../tests/helpers/methodDemos/angular/angularApproximationStudy.m) 与 [angularRepresentationStudy](../../tests/helpers/methodDemos/angular/angularRepresentationStudy.m) 只检验 \(S^1\) 上的模态、节点和混合角向表示，不执行完整空间输运 PDE。后一类剖面可由固定观察点的自由输运公式

\[
f(\theta)=g(x_0-t_0\cos\theta,\ y_0-t_0\sin\theta,\theta)
\]

生成，但这不使该表示误差成为完整离散输运解误差。

参考坐标为一维角图 \(\theta\in[0,2\pi)\)，不是二维 Cartesian 速度数组。连续节点重构明确使用

\[
\exp\{-\varepsilon^2(\theta-\theta_j)^2\},\qquad
\varepsilon=1/h,\quad h=2\pi/n.
\]

这是该图上的 Euclidean Gaussian 核，不是 wrapped 周期距离核，也不是 PDE 默认的 native-ordinate 延拓。核、形状参数和坐标图身份必须随结果与表元数据保留。数组按案例、表示／配置、预算和参考点组织，不能把这些轴当作空间单元轴。

相对 L2、采样 LInf 和 TV penalty 是有限参考网格上的表示诊断；尖束和 delta 型近似的参考分辨率、归一化和截断误差需分别核对，不能仅以一个小表误差认证完整方程或所有阶数的稳定性。

## 验证证据

`TestUtilityStudyModes`、`TestRetainedUtilityStudies`、`TestOdeStudyOutput` 保留有限规模正常控制流、短程数值、真实图形和精确表导出的验证，各自使用当前应用或源码 fixture 的真实路径。有限规模正常研究不是完整默认长程扫描的执行证明。既有数学和数值证据应按实际源码身份解释，不能因展示入口移出 GUI 而删除。
