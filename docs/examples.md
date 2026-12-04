# 数值问题与研究指南

应用入口位于 `toolbox/examples`，按 ODE、椭圆、双曲、抛物、等离子体和辐射输运组织。每个入口的方程、范围、参数、网格和有限规模研究示例以[公开清单](examples.csv)及[随包元数据](../toolbox/resources/experiments.json)为准。图形操作见[工作台指南](experiments.md)。

`custom` 提供离散算法组件，`application` 组合完整求解器；算例负责定义具体问题、扫描和物理误差，不从 doc 加载计算主体。纯方法、几何或有限元族展示保留在测试 fixture 或 API 教程中，不混入应用入口。第三方 Ganapol 参考位于源码 `third_party/ganapol`，不进入 GUI 或安装版应用列表。

## 先选方程、维数，再选研究流程

GUI 的问题卡片对应方程族；先选 **Spatial dimension**，再选 **Study type**。空间精度、时间精度、联合精度、一般模拟、边界验证和计时各有明确目的，界面仅提供实际支持的组合。**Experiment recipe** 选择真实数据配方或研究入口；边界条件不再占据单独的问题卡片。数值方法仍由原具体求解器对象执行。

| 类别 | 具体数学问题 | 部分研究流程 |
|---|---|---|
| ODE | Prothero–Robinson、Van der Pol | 方法比较、时间收敛 |
| 椭圆 | Poisson、各向异性线性椭圆、立方反应扩散 | 单次解、混合边界 patch、空间收敛 |
| 双曲 | 标量线性输运、Burgers、固定耦合线性系统、镜面反射离散速度输运 | 周期/入流/间断传播、精度与边界研究 |
| 抛物 | 热方程、各向异性反应扩散、多孔介质方程 | 空间/时间精度、边界启动、质量守恒、Barenblatt 解 |
| 辐射 | 定向束、Gaussian 脉冲、各向同性入流、制造解输运 | 空间/角向研究、参考比较 |
| 等离子体 | Vlasov–Poisson–Fokker–Planck 松弛 | 碰撞、AP 极限、空间/Hermite/时间/参考研究 |

同一问题的不同离散方法在该流程的算法参数中选择。通用的 `application.hyperbolic.conservationLawProblem` 仍服务于自定义通量；用户算例只提供具体模型。完整入口与分组见 [examples.csv](examples.csv)。

## 开始一次研究

源码根目录先执行 `setupMdeMat`；安装版直接使用命名空间。只添加所选问题目录，不递归加入所有目录：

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

`ellipticStudy` 固定线性各向异性椭圆制造解，`diffusionStudy` 固定反应扩散制造解，`manufacturedBurgersStudy` 固定强迫 Burgers 制造解。三者复用研究调度，不复制离散算法。稳态椭圆只有空间、边界和计时研究，不接受时间步、终止时间或时间细化。

正常研究保留原默认规模。所有参数统一为公开的具名 `options`，默认值放在入口旁的 `<entry>.options.json`；不再使用 `research.config`、`research.study` 或各问题族的隐藏 `config.txt`。完整研究参数过多时，先在工作台装载本例的有限规模研究样例；装载不会计算。

每次计算严格采用有效 options，不再提供自动缩小网格、时间或扫描的执行模式。需要有限规模实验时，明确设置 `resolution`、`degree`、`finalTime`、`dt` 及该问题的扫描向量；GUI 中装载的研究样例同样只是这些公开参数。检查返回的 `Details.Options`，可以核对实际参数及来源。

演化问题用 `plotInterval` 指定固定观察间隔，或用 `plotTimes` 指定节点；两者非空互斥，两者为空是连续预览。间隔模式生成 0、Δt、…、T，必要时追加终点；GUI 显示有效 `[0,T]` 和节点数。显式请求超过 T 的节点仍标为未到达，不延长模拟。显示使用方法实际支持的时间表示；没有相应时间扩展时保留真实接受端点并标注，不修改数值步长。稳态椭圆入口没有这些时间选项。

## 统一参数与个性化配置

入口的具名参数声明决定允许的名称、类型、形状和基本限制；相邻 JSON 提供同一套默认数据。GUI 从这两处读取，不另存一套默认参数。参数优先级为：

```text
<entry>.options.json < configFile 中的个人配置 < 命令行／GUI 直接编辑的显式选项
```

可以只修改需要的字段：

```matlab
addpath(fullfile(root,'examples','parabolic'));
file = string(tempname) + ".json";
mdemat.application.experiment.writeOptions(file,struct( ...
    'method',"h1",'degree',2,'resolution',24,'finalTime',.2,'dt',.01));
r = heatExample(configFile=file,method="fdm",degree=[]);
r.Details.Options
```

这里显式 `method="fdm"` 即使等于源码默认值，也覆盖文件中的 H1；显式 `degree=[]` 清除文件中的二次元设置。省略字段和传入 `[]` 不等价，后者是否允许由该参数的数学声明决定。GUI 中未编辑的参数继承文件／默认值；编辑后的参数作为显式选择保留，不需要逐项勾选。

个人文件可以是 JSON 对象，或只含 `OPTION=参数名=值` 的 `.txt`／`.cfg` 文件。只接受数据，不接受 MATLAB 脚本、构造器、回调、验证器、嵌套配置载入和路径设置。文本格式沿用受限字面量／算术解析器；JSON 不执行 MATLAB 表达式。未知名称、错误类型／维度及已知不相容组合会报错，具体模型还会检查自己的数学约束。原生 MATLAB 调用仍可在允许的位置传入真实时间方法对象或运行观察对象；这些执行对象不写进个人配置。

文件中的 `outputDirectory`、`outputFile`、`inputDir`、`outputDir`、`referenceFile` 相对路径以该文件目录为基准；命令行显式相对路径以调用者当前目录为基准。`configFile` 路径会规范化，文件内容最大 1 MiB。无穷大只在允许该极限的数值参数中使用精确 JSON 字符串 `"Inf"`，例如无碰撞极限；有限参数仍拒绝它。生成包含二维 cell 或无穷大的预设时使用 `writeOptions`／`formatOptionsJSON`，保留布局与数值语义。

保存修改后的默认 JSON，GUI 会在空闲时重新读取；**Refresh source** 可以立即同步。继承值随之更新，显式选择保留。**Export options** 导出可直接用于 `configFile` 的纯参数预设；**Save session** 保存算例选择、显式参数与工作台线程／显示设置，两者不能相互当作同一种文件。详见[工作台指南](experiments.md)。内部 `Config`／`Scheme` 的已声明键和值验证合同仍保留，算例把有效 options 转换成它们需要的配置后再构造物理模型。

## 在线性输运研究中选择非均匀 Grid

`transportStudy` 是标量常速度输运入口，`boundary` 选择周期或入流，`dataPreset` 选择谐波或间断数据，`experiment` 区分模拟与空间研究。求解器和网格独立选择。`domainBounds=[a1,b1,...]` 给出实际计算区间，`waveNumbers` 给出物理波数；不再让同一域尺度参数同时表示半宽和全宽。`meshType="structured"` 使用 Grid；`meshGrading=1` 保留均匀网格，正标量或逐轴向量给出幂次分级

\[
x_{a,i}=l_a+(r_a-l_a)(i/n_a)^{\gamma_a},\qquad i=0,\ldots,n_a.
\]

指数大于一在该轴下端加密；小于一在上端加密。过强分级若使浮点坐标不能分辨正单元宽度，将明确报错。它是非均匀的**结构网格**，不增加第二套 Mesh 类型。`meshType="unstructured"` 继续使用单纯形网格，当前必须设 `meshGrading=1`。

```matlab
addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'examples','hyperbolic'));
r = transportStudy(boundary="periodic",method="sldg", meshType="structured", ...
    meshGrading=[1.5,1.2], dimension=2, resolution=[4,4], degree=2, ...
    integrator="sdirk2", levels=2, ...
    finalTime=.02,dt=.002,cfl=[],verbose=0);
r.Tables
r.State.XDisc.Mesh.Vertices  % 各轴的实际坐标
```

周期和入流研究的 `levels` 后续细化逐一平分原区间，保持嵌套网格；不会在每层重新施加幂映射。`boundary="inflow"` 检查非周期首次穿壁与时变入流；`dataPreset="discontinuous",experiment="simulation"` 保留单位周期域上的单次间断传播，导出物理点值和运行报告。`method="uwdg"` 可在相同非均匀 Grid 上对照，实际稳定步长应按最小单元尺度选择；半拉格朗日转移不要求位移小于单元宽度。结果的 `Details.MeshSelection` 和精度表元数据保留实际选择。

构造任意给定坐标时，库 API 直接使用 `mdemat.data.mesh.Grid({x,y})`；规则幂次网格可用 `mdemat.common.geometry.boxMesh(bounds,resolution,grading=[1.5,1])`。不为简单坐标向量引入额外的数据包装。

## 镜面反射输运

`reflectionTransportStudy` 定义盒域内的封闭输运问题，壁面把出射速度映射为
$v-2(v\cdot n)n$，并把相应分量传回入射方向。`speed` 是各轴的非负速度幅值，
由非零轴的互异符号轨道构造速度集；零速度轴不增加重复方向。每个方向采用相同的
归一化权重，实际速度和权重记录在 `Tables.Velocity`。

```matlab
addpath(fullfile(mdemat.utils.environment.toolboxRoot(),'examples','hyperbolic'));
r = reflectionTransportStudy(experiment="space",method="sldg", ...
    meshGrading=1.5,resolution=4,degree=2,levels=3,finalTime=.2);
r.Tables.Accuracy
r.Tables.Diagnostics
r.Tables.Velocity

b = reflectionTransportStudy(experiment="benchmark",method="sldg", ...
    meshGrading=1.5,resolution=8,degree=2,finalTime=3.25,plot=true);
```

该问题支持一至三维均匀／非均匀 `Grid`。`method="uwdg"` 使用同一物理模型的迎风DG；
`method="sldg"` 使用镜面反射特征的守恒弱交叠。`phase` 的非零默认值让不同方向初值不同，
避免只用全偶场检验反射。`Solution.U` 的列与速度表的方向编号一致。

空间研究复用公共精度调度，误差对所有速度分量分别求物理范数后按速度权重汇总；
只比较总密度会掩盖方向交换错误。`Diagnostics` 保存加权总质量、质量变化、加权L2、
真实步数和完整求解耗时；单个方向的质量可以因壁面交换而改变。

自动SLDG空间研究采用一次BE特征转移，隔离ODE截断误差；迎风DG默认使用RK4，
并根据最细网格的最小单元尺度选择共同固定步长，再用步长减半检查时间污染。
显式 `dt` 和 `integrator` 原样保留，敏感性及科学状态随表和报告保存。
在SLDG中，多次特征投影本身也会改变空间误差，步长敏感性不能全部解释成ODE误差。

`benchmark` 运行一次实际传播，`finalTime` 可跨多个反射周期。脚本的 `plot=true`
分别显示加权密度和代表方向，并叠加真实网格；GUI按接受步观察实际方向分量。
`outputDirectory` 导出精确MAT表、可读CSV和清单；空目录字符串禁用自动输出。

## 怎样解释精度

建议依次进行空间精度、时间精度或联合精度、边界验证、物理 benchmark 和性能测量。

`diffusionStudy` 和 `manufacturedBurgersStudy` 的空间研究细化实际空间离散，并另将时间步减半检查时间污染。时间研究固定同一个半离散系统，仅细化时间步，与独立细步时间参考比较，避免连续精确解的空间误差平台污染时间阶。参考还额外减半一次步长，保存控制差异。联合研究指定

\[
\Delta t_l=\Delta t_0\,2^{-l\alpha},\qquad h_l=h_0\,2^{-l},
\]

其中 `couplingExponent=alpha`。沿这条路径测得的联合阶，不能同时当作独立空间阶和时间阶。静态椭圆问题没有时间或联合时空实验。

`transportStudy` 和 `heatStudy` 保留原有的空间细化流程及步长／CFL策略，其误差仍可能含时间误差；选择 **Spatial refinement** 不等于已证明纯空间阶。先检查表的 `ErrorScope` 和实际步长，必要时独立减小时间步。一般模拟的单次误差与两网格自比较也不能作为收敛阶证书。

研究参数 `degree` 表示多项式次数，`resolution` 是每个方向的初始名义分辨率，`levels` 控制细化层数。`ellipticStudy`、`diffusionStudy`、`manufacturedBurgersStudy` 表中的 `H=1/resolution` 是单位盒上的名义尺度，不冒充非结构网格最大单元直径。`reflectionTransportStudy` 的 `H` 则为实际最大单元直径，非均匀轴按原区间逐次二分。`Dt` 对应实际计划步长；末步截断到目标时刻。动态制造解研究用 `timeMethod` 选择时间方法，镜面输运入口使用 `integrator`；允许值以各入口说明为准。

`Tables.Accuracy` 保留实际比较时刻、自由度、L1／L2／LInf、观测阶及控制差异。误差使用正物理求积，LInf 是采样最大值，不是严格函数上确界。控制变化须不超过相应主误差的 `controlFraction`，才可解释为通过该项隔离检查。这是可重复的经验数值检查，不是任意非渐近序列的严格误差上界证明。

`ScientificStatus="UNRESOLVED_CONTAMINATION"` 表示污染检查未通过，应调整固定空间／时间分辨率或参考步长；不删除不利原始误差，也不将执行完成当作通过。联合研究的 `JOINT_PATH_MEASURED` 只描述已指定的细化路径。不同入口的报告形状可以不同，先检查其帮助及报告字段，不能假设所有 `Report` 都有顶层 `Status`。

`Tables.Boundary` 保存各适用边界的物理误差。椭圆／扩散的 Dirichlet、Neumann、Robin、混合边界与双曲外部状态具有不同数学含义，不能相互套用。`Tables.Benchmark` 保留各次原始耗时，不生成精度阶；具体计时范围以表元数据为准。

## 选择具体物理问题

| 问题族 | 入口和用途 | 解释边界 |
|---|---|---|
| ODE | `protheroRobinsonExample`、`protheroRobinsonConvergenceStudy`、`vanDerPolExample` | 刚性、时间收敛和非线性振荡；`methods` 选择原实际时间方法，不创建统一假求解器 |
| 椭圆 | `anisotropicEllipticExample`、Poisson 专门研究及 `ellipticStudy` | 变系数、漂移、反应、混合边界及空间研究；二次制造解 patch 的单次误差表不能证明渐近阶 |
| 双曲 | `burgersExample`、`coupledConservationExample`、`manufacturedBurgersStudy` 和输运研究 | 光滑 Burgers 参考仅在首次成激波前；激波预设、分量布局及边界受实际 DG 方法限制 |
| 抛物 | `affineDiffusionExample`、`heatConservationStudy`、`porousMediumExample`、`heatExample`、`heatEquationExample` 和扩散研究 | 容量／反应扩散、DoC-LDG 和半离散热方程；时间误差与空间误差分别解释 |
| 等离子体 | `plasmaTimeStudy`、空间／模态收敛、碰撞、参考和渐近研究 | 空间／Hermite 联合细化不是联合时空精度；时间研究需要固定空间与截断 |
| 辐射输运 | `isotropicInflowExample`、`gaussianRadiationExample`、`beamRadiationExample`、`radiationConvergenceStudy` | 真实空间／角向输运及边界研究，不能把单独的角向函数近似当作完整 PDE 解 |

同一数学配置不按求解器拆例。`poissonExample` 固定单位正方形上的正弦模态零 Dirichlet 问题，`heatExample` 固定周期正弦热方程；两者在同一入口选择 `method="fdm"`、`"h1"`、`"ldg"` 和结构／非结构网格。FEM 可设 `degree`，省略采用一次元；FDM 必须省略或给 `[]`，避免静默忽略。FD 的节点误差与 FE 的独立物理求积误差在表中分别标注，不能把范数不同的列当成同一测量。

Burgers 与耦合线性系统各自保留具体入口，通用守恒律算例选择器已移入私有共享实现。热方程质量研究与多孔介质问题分别使用 `heatConservationStudy`、`porousMediumExample`，不再通过公开 `caseName` 切换不同方程。`mergePlasmaResults` 仍是高级工具菜单中的资料整理工具，不占数学问题卡片。

旧入口的单向迁移如下；新代码只保存具体工作流程 ID：

| 旧入口 | 当前入口 |
|---|---|
| `generalEllipticExample` | `anisotropicEllipticExample` |
| `generalDiffusionExample` | `affineDiffusionExample` |
| `conservationStudy` | `manufacturedBurgersStudy` |
| `timeDependentDiffusionStudy`、`boundaryDrivenDiffusionStudy` | `heatStudy(dataPreset="rest",boundary="dirichlet")`（零初值、常值边界启动） |
| `periodicPoissonStudy`、`dirichletPoissonStudy` | `poissonStudy`，分别选择周期正弦或 Dirichlet 仿射正弦数据 |
| `periodicTransportStudy`、`inflowTransportStudy` | `transportStudy`，选择原边界和谐波数据 |
| `discontinuousTransportStudy` | `transportStudy(dataPreset="discontinuous",experiment="simulation")` |
| `periodicDiffusionStudy`、`dirichletDiffusionStudy` | `heatStudy`，选择原边界和谐波数据 |
| `conservationLawExample` | 按原 equation 选择 `burgersExample` 或 `coupledConservationExample` |
| `doublyConservativeDiffusionExample` | 按原 caseName 选择 `heatConservationStudy` 或 `porousMediumExample` |

旧边界入口的域尺度按原半宽／全宽约定转换为 `domainBounds`，波数、初值和有效默认值一起迁移；不会把新入口默认值误当作旧模拟。涉及已删除键的个人文件需要先转换为新预设，程序明确要求复核，不改写文件或猜测优先级。旧通用守恒律／势扩散文件也保留该复核规则。无文件的旧会话保留旧有效默认值，包含通用 Burgers 的 T=0.03。旧嵌套参数不是当前 CLI 的第二套 API。工作台默认独立进程执行；同步批处理入口见[图形指南](experiments.md)。

DoC-LDG 当前的科学例子为一维周期标量、次数至少一；PME 参考支撑需留在计算域内。FDM 的非结构模式采用广义节点差分，与笛卡尔模板有不同离散定义。结构／非结构网格选择不能改变物理问题，也不能把仅适用于某类单元的算法强行用于另一类单元。曲边与 hp 自适应不在当前例子的承诺范围。

每个入口只接受自己声明的选项；并不是所有算例都有同一套物理或扫描参数。公共键使用 lowerCamelCase。`degree=p` 表示多项式次数；内部 `xBasisOrder=p+1` 保持原数学合同，辐射入口的 `orders` 则明确表示基函数阶数，不能直接当作 degree。

| 实验 | 公开控制与数学含义 |
|---|---|
| ODE | `methods` 选择真实方法；PR 的 `finalTime`、`implicitStep`、`explicitStep`、`imexStep`、`splittingStep` 分别控制时间区间和各方法族步长；`lambda` 重建方程及参考 |
| 输运 | `finalTime`、`dt`、`cfl`、`domainBounds`、`waveNumbers`、`advection` 与 `amplitude` 在构造初值／精确解前解析；边界和数据配方在同一入口选择 |
| 等离子体 | `resolution` 保留历史 nx 标签，物理区间单元数为它的一半；`modes` 为 Hermite 模态数，`velocityBounds` 只控制重构／显示范围，速度表示仍定义于实轴 |
| 等离子体扫描 | 时间研究只用 `dtList`；阶数研究使用 `nxList`、`initialModes` 等；参考研究使用 `studies` 与 `referenceNx`／`referenceModes`，不再增加会被扫描覆盖的第二个基础参数 |
| 辐射输运 | `orders=p+1`；Gaussian／beam 用 `velocityPairs` 与独立 `reference*` 控制，inflow／convergence 用 `macroModes`／`microOrdinates`；维度和角向表示共同决定允许的分量数 |

两项时间控制能否同时存在，按实际求解器解释。`ConservationLawSolver` 在启用 CFL 时按接受态计算建议步长，再以 `dt` 为上限；原 `MolScheme` 路径中显式 `dt` 优先于 CFL。不能用通用互斥规则替代这两种已有数学合同。实际采用的步长和方法应从报告／表元数据核对。

动理学入口的 `checkpointPrefix`、`checkpointPostfix`、`checkpointFigureName` 只自定义 Scheme 时间检查点的文件名；空值保留自动名，案例目录仍区分各参数组，最终研究表／缓存／报告继续使用科学身份自动命名。Gaussian／beam 的 `source`、`absorption` 可设为标量，`[]` 保留原模型；修改它们必须设置 `reference=false`，避免把原物理模型的参考当作修改后方程的解。

## 结果、输出和图形

数值入口返回统一外层字段：

| 字段 | 含义 |
|---|---|
| `Version` | 内测版本 `1.0.0`，不代替源码身份 |
| `Problem`、`Experiment`、`MeshType` | 问题、实验和实际网格 |
| `State`、`Solution` | 实际工作态与数值解；不适用时为空 |
| `Tables` | 具名 MATLAB table；无需导出也可查看 |
| `Report` | 原数值／研究报告，可能按方法分组 |
| `Manifest` | 显式文件输出的清单或禁用标记 |
| `Visualization` | 原算例拥有的独立图窗引用 |
| `Details` | 本问题特有的配置、误差和扫描资料 |

默认不绘图、不写文件；显式 `plot=true` 启用本例图形能力，`outputDirectory` 非空才自动导出研究文件，`overwrite=true` 才覆盖。精度研究画收敛图，单次问题画解场和实际网格；实时刷新与最终图以本例能力说明为准。输出使用 CSV、精确 MAT 表及 manifest，不用系数欧氏范数代替物理误差。

```matlab
r = diffusionStudy(experiment="time", outputDirectory="results/diffusion-time");
tables = mdemat.utils.io.readTables(r.Manifest.ManifestFile);
```

`mergePlasmaResults(inputDir,outputDir,groupBy)` 是显式文件后处理，需要已有结果；它不伪造新的模拟解。

工作台或执行对象支持在真实接受步、完成案例和单次求解边界停止。`PARTIAL` 只保留已接受的本次数值数据和已有表，不能当作完整收敛研究；`CANCELLED` 表示尚无接受成果。原数值错误仍为 `FAILED`，同时保留原标识与调用栈。最后接受时刻、已完成案例、阶段耗时和内存采样写入 `ObservationReport`，并可从工作台导出。无法在原生分解内部抢占，采样内存最大值也不代表真实进程峰值。

## 自定义方法和验证

专用算法继续继承具体方法并修改真实阶段。API 使用与阶段派生教程位于 [toolbox/doc](../toolbox/doc/Contents.m)，包括 [MethodExtensions](../toolbox/doc/MethodExtensions.m) 和 [ProjectMethodExtensions](../toolbox/doc/ProjectMethodExtensions.m)；其 `+methodexamples`、`+projectmethods` 为教程提供实际子类。

自己的精度研究可以提供明确的单次求解回调给 `common.execution.accuracyStudy`。回调负责问题、求解、物理误差和参考比较，公共调度不理解 FEM、State 或物理分量。数学合同见[精度研究说明](mathematics/accuracy-studies.md)。案例表元数据保留实际解析的方法与步长；可用 `codeVersion` 记录提交号或源码／安装包 SHA。

源码 [tests](../tests) 验证数学性质、真实方法阶段和生命周期；[benchmarks](../benchmarks) 测量算法、渲染及资源开销。第三方 [Ganapol 参考](../third_party/ganapol) 保留独立来源、原始数据和比较测试，参考截断、求积与 PDE 离散误差分别解释，不当作本项目的 GUI 应用。

本轮实施与验证进度见[计划](plan.md)；[上一轮验收](../outputs/checks/gui-speed-summary.json)保留独立源码身份。历史[工作台验收](../outputs/checks/workbench-redesign-summary.json)保留独立源码身份。所有性能结论只适用于其实际记录的工作负载和运行环境，详见[测量说明](performance.md)。
