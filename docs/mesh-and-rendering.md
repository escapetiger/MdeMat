# 网格选择与实时显示

内测版本固定为 `1.0.0`。同版本不同构建用源码及 `.mltbx` 的 SHA 区分；数据格式的
schemaVersion 表达其实际合同，不与发布版本混用。

## 算例入口

Poisson、输运和热方程研究通过 `boundary` 选择边界数据，按实际需要声明下列控制；并非每个入口都接受全部参数，具体名称和范围以入口帮助及工作台元数据为准。实时调度只影响演化问题的观察：

| 参数 | 含义 |
|---|---|
| `meshType="structured"` | 本方法声明的规则网格，采用真实 Cartesian Grid 或兼容的规则单纯形剖分 |
| `meshType="unstructured"` | 真实扰动单纯形／节点网格，仍按本方法的有限元或广义差分定义计算 |
| `dimension=1/2/3` | 构造模型之前确定坐标维数；保留该入口允许的维度范围 |
| `meshSeed=0` | 独立局部随机流，不改变全局 RNG；入口帮助注明自己的默认种子 |
| `frameRate` | 声明该参数的入口采用实时帧率上限；仅支持无限上限的 Scheme 入口接受 Inf，不能套用到有限范围的其它入口 |
| `plotTimes=[]`、`plotInterval=[]` | 两者为空是实时预览；分别指定节点或固定观察间隔，两者非空互斥 |
| 具名 `options` / `configFile` | 一套公开的物理、算法和扫描参数；相邻 JSON 默认值 < 个人数据文件 < 显式选项 |

先 setupMdeMat，再为所需问题目录添加路径：

```matlab
root = mdemat.utils.environment.toolboxRoot();
addpath(fullfile(root,'examples','hyperbolic'))
result = transportStudy(boundary="periodic",meshType="unstructured",dimension=2, ...
    plot=true,resolution=[8,8],finalTime=.02,dt=.001,cfl=[],levels=1);
state = result.State;
tables = result.Tables;
```

默认无图和文件；只有非空 outputDirectory 启用导出。数值规模和输出由实际 options 决定，不提供隐式短程预设。`result.MeshType` 记录实际选择；checkpoint 保存实际网格、周期关系和源码／模型身份。

```matlab
addpath(fullfile(root,'examples','elliptic'));
e = anisotropicEllipticExample(meshType="unstructured",resolution=4,method="h1",plot=true);

addpath(fullfile(root,'examples','parabolic'));
d = affineDiffusionExample(meshType="unstructured",resolution=4,method="h1", ...
    finalTime=0.02,dt=0.002,plot=true);

addpath(fullfile(root,'examples','hyperbolic'));
h = coupledConservationExample(meshType="unstructured", ...
    dimension=2,resolution=4,finalTime=0.02,dt=0.002,plot=true);
```

这些真实问题入口分别组合兼容的椭圆、扩散及守恒律方法，网格随所选方法真实构造。椭圆显示最终解场；声明演化观察能力的扩散／守恒律例子按实际接受态刷新，仍由原算法推进，不由 GUI 生成另一套解。每个具体方法可以独立构造和继承，不交给统一的大求解器分派。方法族和几何展示仅作为源码验证 fixture 或直接库 API；安装用户的应用入口按问题目录组织，数学范围见[算例与实验](examples.md)。

## 构造自有离散

```matlab
mesh = mdemat.common.geometry.boxMesh([0,1,0,1],[8,8], ...
    type="unstructured",periodic=true,seed=3);
element = mdemat.common.fem.modalElement("triangle",2);
space = mdemat.common.fem.Space(mesh,element);
solver = mdemat.application.hyperbolic.UpwindAdvectionSolver( ...
    space,mdemat.common.dae.structured.BeIntegrator(0.1));
```

`boxMesh` 用一致的 Kuhn 剖分和内部顶点扰动生成一至三维网格，保持盒边界晶格不变。
周期面必须按真实平移配对；不是把边界面删掉。最大相对扰动限制避免仿射单元翻折。
它不生成曲边几何或自适应网格。任意合法的现有 Mesh/Space 可直接传给兼容算法，
并不要求使用这个盒域便利函数。

有限元参考元的数学适用范围保持明确：H1 矩形 Qp/三角 Pp、RT/BDM 等使用自身合法单元；
CR 只在其支持的单纯形上，规则单纯形晶格是其结构网格选择；板问题的矩形 BFS 与三角
Morley/Bell/Argyris 是显式的不同元族。不会给矩形强行套三角对偶。

FDM 在 Grid 上仍用原 Cartesian 模板，在 Triangulation 上用
`GeneralizedLaplacianOperator` 的节点多项式广义差分，邻域先按真实边拓扑的 K-ring 扩展，
不跨断开分量，不改为 FEM。
周期节点会取商，`Plan.Points` 才是独立未知量坐标；`MeshVertexToNode` 给出原始顶点映射。
这两个量也通过求解结果的 `Coordinates` / `VertexToNode` 暴露。
局部 p 次多项式的二阶微分通常为 $O(h^{p-1})$，p=2 不能普遍宣传二阶。
任意点云并不自动具有最大值原理或耗散性，见[差分数学合同](mathematics/fdm.md)。

SLDG 采用真实交叠积分，一至三维仿射单元支持非均匀 Grid 和单纯形。
非均匀 Grid 的矩阵使用有序轴交叠和矩形张量积分；三个 transport 算例支持
`meshGrading=1.5` 或逐轴指数（如 `[1.5,1]`），默认 `1` 保留均匀映射。
非均匀仍是结构网格，非单位分级不能与 `meshType="unstructured"` 混用。
均匀 compiled tensor 原高速核保留。当前通用周期核要求轴对齐盒域，长位移先按实际盒域周期约化；非周期入流在特征首次
穿越边界的时刻求值。目前该入流几何要求凸域；非凸域须选通用 Upwind 或另做特征穿越专项，
不能以包围盒冒充物理边界。详细公式见[输运与扩散](mathematics/transport-diffusion.md)。

## 显示与性能合同

自动布局为每个字段、分量和空间数据集创建独立 Figure；一维比较曲线可在同一个科学图内叠加。
缺少字段或分量的参考数据不会生成空窗口。用户显式手写的多 panel 布局仍按其声明执行。
自动窗口默认选择真实主屏（`monitor=0`），不把 `MonitorPositions` 第一行当成主屏。
窗口按完整 `OuterPosition` 排列，屏幕边缘留出余量；数量较多时保持可读尺寸，超出
平铺容量的窗口在屏内错层排列。一张科学图仍独占一个 Figure。
会话初始化和关闭重建时定位，实时更新保留用户拖动、缩放及借入窗口的位置。
独立研究算例的 `namedFigure` 只重排同一 registry 中仍处于自动位置的窗口。

```matlab
session = mdemat.utils.visual.Visualizer(layouts,monitor=0); % 主屏
% monitor=1/2/... 显式选择 MonitorPositions 对应行。
fig = mdemat.utils.visual.createFigure(outerPosition=[80,100,560,420]);
```

`position=` 继续表示调用者指定的内容区矩形，与 `outerPosition=` 互斥。
两者区别遵循 [MATLAB Figure 位置属性](https://www.mathworks.com/help/matlab/ref/matlab.ui.figure.html)。
Grid 的默认场显示在各维使用 `closedCells=true` 的闭单元采样，覆盖完整域边界，单元内
Connectivity 不跨 DG 面连接，也不平均重合端点的两条迹；误差求积与原公共默认采样不变。
闭单元的对角剖面使用缓存的几何稀疏插值权重，NaN 分段保留间断。闭单元样本使用实际
`Coordinates`／`Connectivity`，自定义回调不能假定存在张量 `Axes`。显式请求的张量采样与
3D tensor/slice 仍遵循各自的数据合同。


```matlab
scheme.setObservation('plot',struct( ...
    'ShowMesh',true,'MaxFrameRate',10,'Times',[]));
```

`Times=[]` 时，普通实时原生 panel 在**采样之前**按墙钟限频，初值、实际最终接受态与
checkpoint 强制绘制。`MaxFrameRate=Inf` 请求每个接受步；它不改变 dt、数值解、历史或误差表。
用户 RenderFn 保持原调用时刻和异常语义，不因默认限频被悄悄跳过。

`Times` 非空时保留全部明确请求的科学时间及原 accepted-step 样本插值，不额外混入首末帧；
例如 `plotTimes=linspace(0,0.5,11)` 恢复十一幅指定时刻图像。默认算例现在采用实时帧率控制，
物理参数、时间步和研究扫描不变。checkpoint 可额外强制绘制。文件输出不靠丢帧加速。
未附有效可视化 observer、显式关闭绘图模式/采样，或会话已 `finalized` 时不做显示采样。
删除单个自有 Figure 不等于结束会话：下一次明确请求的 render 按原有合同重建窗口。
关闭借入 Figure 则给出明确诊断，不代替调用者创建新的外部窗口。

原生二维 surface/patch 更新 CData，线图更新 YData，图例、颜色条、轴布局与物理网格边复用。
图元被删、几何/样式/分量或实际轴变化时重新构建。三维 points 同样复用；原生三维 slice
仍保留完整构建路径。二维非结构网格显示单元内采样面，三维非结构网格默认 points，避免虚构 tensor slice。

执行层向工具传普通值 `view.Mesh.Coordinates` 与 `view.Mesh.Edges`，工具不认识 State/Space。
显示 Connectivity 是 DG 单元内的采样细分，允许同坐标的两条迹；Mesh.Edges 是真实计算网格。
缓存只保存静态采样计划/几何，按实际 Space 和 Element 身份失效；公共采样仍验证外部记录。

计时分开报告首次创建、同一帧集合的完整更新、采样和强制 drawnow；实时限频的帧数减少另列。
不能把独立图元基准外推为任意 PDE 的总加速比，也不承诺所有机器都低于某一观察占比。
当前实测及原始证据见[性能说明](performance.md)。
