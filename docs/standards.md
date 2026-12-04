# 六层共同程序设计规范

本规范适用于 utils、data、internal、common、custom、application。采用 **具体算法对象和有数学意义的继承，函数实现独立数值运算**。统一风格、职责、所有权与验证；不同方法保留自己的阶段、参数和工作区接口。具体方法→专用方法的阶段级派生是正式使用方式。

当前内测发布版本统一为 `1.0.0`，开发批次不递增版本号。验收记录必须同时绑定实际源码和
安装包 SHA；持久化 schema 按真实格式单独维护，不以固定发布版本代替格式验证。

## 1. 全项目共同原则

1. 公共组件用对象表达稳定的数学概念、算法配置、计算状态或资源所有权。
2. 一个对象必须能够用一句话说明职责，并写出不变量；单纯转发另一个函数不足以成立一个类。
3. 方法族、具体方法和专用方法通过继承复用真实数学步骤，独立组件通过组合协作。形状、接受态和失败合同可共享；改变递推的子类必须单独声明数学性质，不能凭父类型继承阶数或约束证书。
4. 数据、计算工作区、物理模型、运行组织与观察输出分别归属明确的所有者。
5. 同一权威状态只保存一份。派生缓存允许存在，但必须定义依赖、失效与清理规则。
6. 数学含义不同的操作分别命名；接口风格一致不等于公式或算法统一。
7. 不因范式调整宣称性能提升。收益必须来自相同数学问题、精度与计算范围的实测对照。

## 2. 各层职责与允许依赖

| 层 | 公共组件职责 | 表示与组织 | 允许的项目依赖 |
|---|---|---|---|
| utils | 与数学对象无关的配置基础、IO、计时、图形资源和数值数组工具 | 有生命周期的组件用对象；简单操作用函数 | utils |
| data | 数学对象与基础数据结构，维护表示不变量 | 必要的值对象或具有明确所有权的对象；普通记录用 struct | data、utils |
| internal | 私有实现机制和固定数值记录协议 | 私有函数为主，必要时小型内部类 | internal、utils、必要的 data |
| common | 跨问题的数值算法和通用计算过程 | 算法对象提供公共入口，内部使用数值函数 | common、data、utils、受控 internal |
| custom | 特定数学结构、离散方法及算法组合 | 通过组合形成专用离散组件 | custom、common、data、utils、受控 internal |
| application | 物理问题、模型、完整求解器与科学诊断 | 问题对象与完整求解器分工，组合下层组件 | application 及适当的下层公共组件 |

上层可以直接调用合适的底层组件，无须逐层转发。internal 不是依赖链的必经层，不承载公共算法，也不回调 common/custom/application 构造器。跨所有者的恢复由实际所有者组合各自 codec，避免在底层引入全局解码器。

common 内部的依赖应无环；例如 optimize 可以调用 linalg，linalg 不反向依赖 optimize。允许的依赖不意味着每个组件都必须使用它。

### utils

- Timer、进度监测、图形资源等需要明确生命周期的组件使用对象。
- 数组误差归约、索引转换和一次性文件操作可保留独立函数。
- 不理解 State、Mesh、有限元空间或物理变量语义；上层先完成采样与重构。
- 不为收纳静态函数创建无状态 Utils/Manager 类；资源对象只释放自己取得的资源。

### data

- Function 明确域、值域、输入输出轴与导数合同；Mesh 明确拓扑、几何及编号；MatrixFactors 明确重构、维度、度量和秩约束。
- 数学对象可以提供求值、访问和维护自身不变量的操作，不承担 PDE 求解或运行调度。
- 数组、标量配置、采样表和结果快照优先使用原生值；不建立统一 Array/Tensor/Operator 父类。
- 基础表示优先稳定或不可变；若支持修改，必须公开修改边界及版本/缓存失效合同。
- 不复制保存可直接推导的大数组。缓存仅在真实消费者和测量依据下引入。

### common

- 有持续配置、历史或缓存的算法以对象作为主要入口，用户不必传递内部 work 记录。
- 完整数值方法提供具体类型和实际可覆写的 protected 数学步骤；调用方注入真实对象，不能先降为方法名或系数再执行另一套算法。
- 无需持久状态的一次性数学操作可以保留函数；应在模块文档中标注为独立操作，而不再提供等价的空包装类。
- ODE、DAE、线性求解、非线性求解、插值和求积分别表达自己的数学问题，不继承一个总 Solver/Algorithm。
- FEM、FDM、SPM 保持独立的方法体系；空间对象、求积规则、算法工作区分别维护自身合同。
- 不导入 custom.execution.State/Scheme 或具体应用，不推断 U/G/F 等名称的物理含义。

### custom

- 以明确名称表达专用职责，如 DG 装配、SL 转移、动理学分解，而不是不断扩大的通用 Scheme。
- 可以继承common中的具体方法，只修改一个实际阶段或完整数值步；不同方法族保持自己的阶段签名。特化改变方程或验收残差时必须显式声明。
- 负责从特定离散结构产生数值方程、算子作用和必要重构，通过组合调用公共算法。
- State 保存有明确消费者的离散解及必要元信息；不作为配置、分解缓存、图形和 IO 的统一容器。
- 专用组件可以管理必要工作态，但不再复制公共时间积分历史或建立第二套运行循环。

### application

- 问题对象表达方程系数、初值、边界及物理参数；不保存迭代器缓存和图形句柄。
- 完整求解器选择、组合和组织离散组件、积分器与观察者；不把所有数值公式写进一个大类。
- 物理守恒量、误差解释与科学验收属于应用或相应数学方法，不放入底层通用监测工具。
- 一次性问题可以直接用 struct 表达；只有实际存在稳定行为或不变量才建立问题类。

## 3. 类、值、handle 与函数的选择

| 情况 | 首选 | 必须说明 |
|---|---|---|
| 简单参数、结果、诊断、数值快照 | 数组或 struct | 字段、轴、单位、版本及可选项 |
| 稳定数学对象，复制应相互独立 | 值类，或不可变对象 | 不变量、复制语义及修改方式 |
| 积分器、分解工作区、资源管理 | handle 类，确有需要时采用 | 状态机、唯一所有者、共享限制和释放语义 |
| 单步公式、权重生成、局部运算 | 私有函数/方法 | 数学前提与输入输出 |
| 有独立公共价值的一次性算法 | 包函数 | 为什么无需计算对象，避免双重等价入口 |

数据层不一律值类；算法层也不一律 handle。现有 handle 数据对象迁为值类前，必须审查身份比较、共享、缓存、序列化和消费者，不能机械修改 classdef。

## 4. 继承与组合

- 继承适合方法族→具体方法→专用变体；组合适合线性求解、预条件、空间装配和输出等独立组件。新增基类须列出实际子类、公共不变量、使用前提和共享行为。
- 不以“将来可能扩展”作为唯一理由；也不因只有一个子类就自动删除有数学价值的合同。
- 基类不通过大量空方法、布尔分支或类型判断迫使子类适配不同数学问题。
- 不建立无实际资源/数学意义的 Manager、Context、Registry 或 Adapter。
- 不按继承边数机械删除；具体方法及其专用子类可以有清楚的多层结构，但每层必须承担可定位的数学或所有权职责。
- 优先给不同方法共享系数、局部计算和求解组件，而不是共享庞大可变基类。
- 具体方法的系数定义很短不构成删除理由；稳定方法身份和实际子类阶段扩展同样是价值。private→protected只开放必要数学步骤，接受态、资源和安全校验仍受保护。
- 复制、缓存、完整solve与恢复路径都必须保留派生行为；有可覆写方法但真实路径绕过它，不算支持扩展。

## 5. 权威状态与缓存所有权

| 内容 | 权威所有者 | 其它对象如何使用 |
|---|---|---|
| 物理参数、初值和边界定义 | 问题/模型 | 只读引用或明确的值快照 |
| 网格拓扑与坐标 | Mesh | 通过稳定引用或版本绑定 |
| 基、对偶、自由度和空间映射 | 相应空间/离散对象 | 使用其公开数学接口 |
| 当前接受时间、演化解和方法历史 | 时间积分器/演化对象 | 求解器与观察者读取接受点 |
| 静态方程最终解 | 静态求解器的结果 | 下游读取或显式转换 |
| 阶段数组、Jacobian、矩阵分解 | 实际计算组件 | 仅在依赖与有效期内复用 |
| 图形、输出流、进度显示 | 观察/输出组件 | 接收事件和采样值 |
| 持久化状态 | 版本化数值快照 | 显式恢复，重建缓存与资源 |

公共 ODE/DAE 积分器使用原生数值数组，低秩演化使用 MatrixFactors，不依赖 custom.execution.State。通用运行内核可以传递上层提供的状态载体而不解释其类型语义。State.AcceptedTime 是绑定方法对象的只读视图；History.time 保留诊断采样标签，不充当权威推进时钟。不得双向同步两套可变时间状态。

矩阵、基、网格、测度、边界、步长或方法发生变化时，明确哪些缓存失效。不按尺寸相同推断缓存有效，不建立无界全局缓存。handle 对象提供普通数值快照；不得假定别名赋值等于独立复制。

## 6. 公共接口与生命周期

类名采用 PascalCase，方法/函数采用 lowerCamelCase；延续已有 PascalCase 属性与记录字段、lowerCamelCase name-value 参数的主风格。数学短名 U/M/L 可用于有明确公式说明的局部变量，公共参数优先表意。

方法名称按数学含义选择，不强制所有类实现相同方法：

| 对象 | 主要操作语义 |
|---|---|
| 积分器 | initialize、advance、solve、snapshot/restore、reset |
| 线性/非线性求解器 | solve；分解复用组件可有 factorize |
| 插值器 | evaluate；支持实际复用时提供映射构造 |
| 求积规则 | 生成节点/权重；积分操作明确测度与布局 |
| 数值空间 | evaluate/既有 eval、插值、矩求解、投影分别表述 |
| 观察组件 | 接收接受点事件、更新显示、导出与关闭 |

这些是语义约定，不要求批量重命名所有现有 eval/diff 方法。精确的新 API 应逐模块形成映射后实施，不保留多个没有差异的永久入口。

统一基本生命周期不等于统一所有算法接口。RK阶段、IMEX显隐阶段、BDF历史、KSL子流、Newton线搜索可使用各自自然参数；不新增全算法共用的StageContext、回调字典或布尔能力组合。

对持久计算对象采用以下状态语义：

1. 构造：验证方法与配置，不启动完整计算或产生外部输出。
2. initialize：开始新问题，明确重置解、时钟、方法历史和已有缓存。
3. advance：从接受点提出候选，成功后一次提交解、时间和方法记忆。
4. solve：方便的完整运行入口，调用同一推进机制；默认开始新运行，续算必须明确。
5. restore：验证数值快照、模型/方法/空间身份，重建缓存与资源，不重放初值。
6. reset：清除数值运行状态；不隐式改写用户配置或删除已输出文件。
7. close/delete：释放自有资源；不关闭调用者窗口、流或其它对象。

非演化对象只采用有意义的部分。initialize 与 restore 可以共用准备函数，但语义不同。配置变化先验证再提交；运行中的数学配置默认冻结，修改后重新初始化或显式重建受影响组件。

## 7. 通用执行与算法对象的边界

不保留两套时间推进组织：积分器管理接受时间、解和方法历史，应用求解器只管理整个任务生命周期。运行器负责观察调度、停止请求及输出组织，读取积分器的接受点，不另存可独立修改的数值时钟。

common.execution 保留运行、观察、停止、续算与资源机制。具体方法实现自己的阶段；Lie/Strang数值组合由common.splitting中的实际方法负责。不能在选择式包装类与函数中保留两套数学循环，也不能让运行后端成为公共阶段扩展的唯一入口。

ODE 与 DAE 采用一致的对象使用习惯，但分别维护方程：

\[
M(t)\dot u=f(t,u),\qquad R(t,y,\dot y)=0.
\]

积质量问题通过 q=Mu 明确变换；SL 转移保持其双时刻数学结构。共享 RK/BDF 系数、具体线性与非线性求解组件及数值内核，不以同一基类隐藏一致初值、约束、阶段残差或多步历史的差别。

具体方法直接构造；构造边界可用有限工厂。以下普通 ODE 接口保持接受态所有权：

```matlab
integrator = mdemat.common.ode.Sdirk3Integrator();
[u, report] = integrator.solve(problem, u0, [0, 1], dt=0.01);

integrator.initialize(problem, u0, t0);
[u, info] = integrator.advance(t1);
```

普通 ODE、残差 DAE、structured 乘积质量/增广族分别维护自己的数学合同；数值恢复必须同时匹配方程和具体方法身份。用户可在custom继承具体方法的stage、残差构造、阶段求解或完整步，候选成功后才提交。阶段修正须同步K/KI/KE和依赖缓存，并独立验证修改后阶数与残差。

## 8. 数学合同、失败与持久化

公共组件的帮助必须说明：数学问题、域/值域、数组轴、单位/测度、复共轭约定、有效方法范围、输出与失败语义。插值、拟合、矩求解和投影分别命名；BDF 历史与用户轨迹分开。

COMPLETED 表示运行完成，不自动表示收敛、科学验证或物理正确。诊断分别记录真实/缩放/预条件残差、约束缺陷、步长和目标函数。绝对/相对容差明确单位；小步长不能单独证明收敛。

只有支持真实回滚的算法可以拒步重试。可变状态在失败后不能假称仍为接受点。观察或 IO 失败不撤销已经接受的数值步骤；保留原始异常及阶段、时间、迭代上下文。

快照保存数值状态、必要方法历史和显式身份；不保存图形、文件句柄、缓存分解或可执行的类名/回调。每个实际所有者维护自己的 codec。文件格式与源 API 分别验证，记录中的类名不能直接决定执行代码。

身份必须能区分具体方法及其专用变体。未知子类不能恢复成基类；固定内置映射与调用方提供可信具体原型是允许的恢复方式。安全codec的白名单不是需要用任意注册器替换的算法分派。

## 9. 性能与验证规则

- 热循环复用阶段数组、固定求积/插值数据和有效分解，预分配明确工作量。
- 显式矩阵、稀疏矩阵和 matrix-free 作用按实际问题选择，不强制 Operator 对象包装。
- 多右端共享合适的算子和分解；避免为了布局统一展开大型 Kronecker 矩阵。
- 观察者只读取接受点；采样、图形、内存测量和写文件分别设频率，默认行为明确。
- OOP/函数式比较必须采用相同方程、方法、精度、步数、历史与输出；分开测构造、准备、单步、完整运行、采样和 IO。
- 分别报告 retained/scratch/output、原生进程采样与实际峰值；保存原始 timeit/profile 数据与负结果。
- 数值重构保持原容差、收敛阶、正交性、约束、守恒和历史合同；禁止通过缩规模或放宽断言掩盖失败。
- 同时检查新运行、重复运行、部分运行/恢复、异常清理、对象别名、缓存失效和外部目录安装。
- 文档规范不产生 MATLAB 测试通过或性能结论，验证报告须绑定实际源码与交付物。
- 原生加速只封装独立数学内核，保留 MATLAB 参考路径和上层真实阶段；检查公开可变记录后再访问索引。不得以 fast-math、删验证或降低精度换取提速。
- 编译使用新的 MATLAB 进程，记录源码/二进制 SHA、编译器、平台及选项；打包拒绝不匹配产物。普通运行不要求编译器，显式 native conformance 单独验收。
- 自动选择依据同输入测量；小问题或不支持的存储/范围可回退。非法输入、数值容量及算法错误不能被捕获成“可回退”。没有可重复整体收益的候选应撤回，不保留新增复杂度。

## 10. 设计与验证审查

提交设计前逐项检查：职责能否一句话说明？不变量是否明确？状态有无唯一权威？继承是否可替换？缓存何时失效？重复运行是否隔离？失败后解和资源是什么状态？公共入口是否重复？数值记录如何校验？性能收益是否实测？

修改以小批次进行；先用独立数学参考复现问题，再贯通真实消费者、帮助与 codec。每批验证数学、生命周期和派生阶段，必要时作同条件性能测量。完整测试、Code Analyzer、打包与独立安装分别验证，不能把增加类或减少函数本身作为成功标准。

## 11. 实际阶段与恢复边界

`Element` 的实际候选基、对偶和映射阶段由具体元执行，基类维护验证后的表示、求积与变换缓存。`BilinearForm` 的稀疏装配和 Matrix-free 作用必须调用同一 `localMatrix` / `integratePair`；`FiniteDifferenceOperator` 的矩阵与作用必须使用同一组已验证 stencil。派生数学参数分别通过 `elementParameters`、`formParameters`、`algorithmParameters` 声明，不能只改变公式却沿用已有缓存身份。详见[有限元方法对象](design/fem-method-objects.md)和[应用求解器](design/application-methods.md)。

有状态观察使用实际 `ProgressMonitor` 对象。入口保留调用者选择的派生类型，不能重构为通用监测器或把它降成设置 struct。采样/输出/报告阶段可以覆写；接受计数、数值时间和已累计统计不能被报告装饰改写。调用者对象的复用必须显式 `reset`，输出失败不撤销已接受的数值步。独立误差归约、索引、权重与格式化继续使用函数。

本地 `captureWorkspace` / `restoreWorkspace` 只恢复同一实际所有者的已声明数值状态和缓存，受运行与重入 guard 保护；派生类通过真实 `captureMethodWorkspace` / `restoreMethodWorkspace` 声明额外缓存，不反射所有属性。文件 `snapshot` / `restore` 仍要求完整接受边界与必要历史，保持显式类型和版本验证。运行时帧中的 `Owner` 引用、借入对象和分解缓存不得写入 checkpoint；框架不承诺撤销外部句柄、回调、图形或文件的副作用。

checkpoint 的配置布局准备在复制出的目标状态上执行，应用只补齐已验证配置所定义的分解与尺度，再执行原严格身份校验。不能通过重放初值、清空历史、替换派生类型或放宽校验来解决恢复失败。完整合同见[时间工作帧](design/temporal-runtime-workspaces.md)、[进度监测](design/progress-monitor.md)与[实际阶段示例](../toolbox/doc/ProjectMethodExtensions.m)。这些实现说明不替代实际数值与交付验证。

## 13. 构造、阶段与提交的具体约束

- 基构造器只建立自己的不变量，不调用依赖叶子参数的虚方法。需要跨继承层收尾的 Scheme 使用实际叶子显式 `completeConstruction`；数值方法在自己的参数就绪后生成工作区或表达式。
- 对象扩展点是实际数学阶段。ODE/DAE 的候选输出和诊断必须同时验收；structured 的公开 sealed `step` 委托方法族的 protected `computeStep`，保留该方法自然的参数签名。
- 只有同一数学合同才覆盖同名方法。额外必需的输入或不同输出类型要用独立名称或组合，例如普通 DG pair、加权 pair 和扩散消元。
- 公开空闲重绑定必须验证 horizon、布局、度量和数学参数；成功后清理全部依赖缓存。单次求解中配置被冻结，或在提交前检查声明身份；同尺寸不是同问题。
- 模型字段角色由实际 owner 声明。基础 serializer 保留调用者给出的全部数值字段，不能靠名称猜测 analysis、components、budget 是否为物理参数。旧文件的固定语法仅在版本化读边界应用。
- 派生参数的缓存身份使用小型普通记录，例如 `spatialParameters`；不复制完整 Mesh/Space 来反复求哈希。外部可变闭包无法自动认证，须显式 reset 后重建。
- 文件恢复、同 owner 运行帧恢复、独立数值复制是不同操作。权限收紧须同步 codec、真实消费者和测试；原 schema、合法历史槽、一般 tableau 和数值断言必须保留。
- 保留稳定的错误 ID；仅新增非法候选/重入等实际合同所需的诊断。已有记录字段或历史 `mdemat:tools:*` 标识不机械重命名。`eval`、`diff` 等数学短名保持原含义。

既有公开名称的本轮决定：`nXDims` / `NXDims` 保留各对象现有大小写，`scales`
保留其已声明的物理/坐标缩放语义，`basisName` 保留请求编译基资源的语义；
它们目前不是同一公共合同，不为表面一致引入同义属性或重写历史记录。
新增接口按本规范命名。只有实际消费者和数值 codec 全部迁移后，才另行发布这些名称的变更。

## 14. 图形实验与接受边界控制

工作台调用原算例，不复制计算主体或引入统一算法继承层。应用目录按实际问题组织；方法／几何／有限元族 fixture 和第三方参考不混入安装应用清单。静态元数据须与真实 arguments、研究键、网格及绘图能力共同验收；只接受值数据，不 eval 用户文本。选择与进入页面、装载样例不启动计算，短程验证与正常研究明确区分。

工作台使用类型明确的参数控件及必要的高级结构记录；算法选择暴露原有真实参数，不新增没有消费者的统一 solver。实时显示是呈现设置，后台执行时与数值入口的原生 plot 分开。实际数学阶段仍由数值对象执行，UI 不解释 State 内部，也不重新管理方法历史。

停止请求通过 `RunControl.requestStop` 标记；数值驱动只在真实提交的接受步、完成案例或单次求解边界处理。**停止不是观察回调失败**：观察回调异常必须隔离并记录，不能以回调抛错穿透来代替停止协议。受控作用域中的专用 `mdemat:execution:Stopped` 在必要终态观察、物理表示恢复和资源释放后转移控制，各层识别它为 PARTIAL／CANCELLED，原数值异常仍为 FAILED。无作用域的原 API 停止与返回合同保持不变。

`Snapshot`、`Time`、`Boundary` 只能更新为真实 accepted／solved／case 数据；`CurrentBoundary` 可以描述 prepared 或当前停处。新案例准备不得覆盖上一个已接受成果、身份或时间。复制出的部分可变 State 要独立固定其接受时刻，原 owner 随后 reset 不得改变已导出的接受身份。只保存已完成案例的误差表，不把一个未完成案例补成精度研究。

图形 owner、单次运行 owner 和数值方法 owner 各管自己的生命周期。MATLAB 析构不能靠 return 延期；普通 close 可以请求接受边界停止，直接 delete 必须解绑监听并释放自有 UI，保持正在调用栈中的数值 owner 有效。timer 不是并行线程，不能在原生分解内部抢占。显示已有会话或 Figure 不转移资源所有权，不反射其它数值对象属性。

`COMPLETED`、`PARTIAL`、`CANCELLED`、`FAILED` 分别呈现；完整、部分和历史结果必须标明来源，历史只在显式选择后展示。`ObservationReport` 保存本次状态、原因、接受时刻、案例、阶段、配置和内存样本；采样最大值不是真实进程峰值。报告树展开与表预览有明确边界，精确表仍完整导出。运行报告及部分数值值记录须说明省略项，不冒充通用 checkpoint 或任意对象序列化。

作用域资源采用 `onCleanup` 等确定性清理；嵌套回调捕获其清理资源时显式解除共享工作区引用环。验收至少覆盖真实 timer、停止前无接受数据、提交后停止、已完成案例汇总、失败诊断、深层报告、部分数据读回、嵌套图窗、路径恢复和独立安装。不能通过放宽数值容差或隐藏失败来使 GUI 测试通过。

长期持有的监听回调优先使用文件内局部函数，仅捕获必要参数；避免监听器反向持有包含其清理 guard 的父工作区。需要顺序释放时明确执行监听器、独立图窗、App 和文件恢复，不能依赖多个 `onCleanup` 对象的销毁顺序；见 [MathWorks 清理规范](https://www.mathworks.com/help/matlab/ref/oncleanup.html)。测试在函数返回后立即核对自有资源基线，不能把 MATLAB 进程退出当成清理成功。

### 工作台响应与数学问题导航

默认入口为原生 MATLAB GUI。`ExperimentApp` 显式拥有可复用 `WorkerSession`，`ExperimentRun` 只借用并拥有单次结果；一个服务 timer 合并 IPC 轮询、脏控件和低频源检查，worker owner 不另开轮询 timer。PCT、Python、HTTP、浏览器均不是默认 GUI 依赖。timer 不会抢占原生分解，因此真实计算由独立 MATLAB 完成。

跨进程使用受控原生 MAT 记录：命令、进度、有界物理帧、一次终态。静态几何身份包含实际坐标、连接、迹和物理网格，不能只比较尺寸。相同几何只写一次；帧值不改变数值解，失败要记入诊断。观察原始接受态与物理表示替换分别通知，`sampled` 不是新的接受步。后台实时预览不得创建 Figure；GUI 复用自有图元，绘制使用节流，用户关闭的图不自动重建。

只对实际改变的字段写控件。源码无变化时跳过目录解析和编辑器重建；强制刷新与运行前内容核对仍使用实际字节 SHA。缓存以真实源/结果版本失效，不能因尺寸相同复用旧数学数据。工作台不能为了源同步清主会话的类或正在调用栈中的函数。

算例按数学问题及初边值配置命名，不能按求解器复制同一问题。代码转发也不等于数学问题相同；Burgers 和耦合线性系统保持具名可发现性。报告树按展开生成，行/列/字符预算先于大字符串拼接；完整导出保持原始数据。主题只改自有组件，字体检测回退，不设置全局 groot 默认。

进程、路径、RNG、线程、目录和图形均按实际 owner 释放。重复运行需验证同 PID 与数学值一致；关闭必须验证真实接受态、恢复归档、进程退出和 IPC 回收。异常关闭时无消费者的终态保存到专用 RecoveryDirectory，不删除用户数值输出。OS 监护只能清理明确自有进程和目录。

性能必须采用相同问题、预算、线程、可见性及阻塞 drawnow，分开记录启动、计算、采样、几何、MAT 读写、图形提交和实际刷新。原有 Visualizer 已复用图元时，不能以反复重建 Figure 的人为基线宣称实时渲染提速；负结果也保留。图形/进程/源协议验证和数学回归分别报告。

当前版本固定 1.0.0。原生协议见 [GUI 设计](design/gui-runtime.md)。


英文工作台采用稳定 ItemsData 表示控制协议，展示文字不作为模式分派。参数按数学职责分类，Direct／Research 各保留
一份权威草稿；分类与搜索只改变可见索引。未知新参数进入 Advanced，删除参数保留显式冲突，不因隐藏而丢弃。

显示调度与数值推进分离。指定时间节点必须同时记录 requested/actual accepted time，跨步节点可共用实际端点；
不得插值冒充接受态或偷偷改变时间步。显式存留有全运行帧数与字节上限，超限报告但数值继续。
科学摘要仅导出采样计划与完成情况，普通帧属于明确请求的原始导出。回看、导出不运行模型回调。

稀疏矩阵校验必须保留隐式零结构；有限性检查使用显式存储值，避免 `isfinite(sparseMatrix)` 生成全矩阵逻辑量。
等价性必须覆盖 NaN／Inf／复数与失败时接受态一致性，性能测量不得将 WHOS 临时数组字节冒称进程峰值。

## Example input authority

Application examples use one native named `options` interface. The native
`arguments` block declares mathematical type/shape/validator contracts without
named defaults; the adjacent `<entry>.options.json` supplies all defaults.
Required positional arguments keep their native syntax. Resolve before deriving
model callbacks, equilibria, domains, basis sizes or internal Config/Scheme data.
Do not add a parallel `research.config` / `research.study` input hierarchy.

Precedence is **source defaults < optional `configFile` data < explicit options**.
Presence matters: an explicit value equal to a default and an explicit `[]` stay
explicit. Personal files contain public options only; unknown keys, ambiguous
JSON keys, recursive file loading and executable data fail before numerical work.
Native method objects and existing callback arguments remain CLI-only contracts.

GUI metadata adds descriptions, categories and examples; it does not duplicate
numerical defaults or invent shape restrictions from one scalar default. Source
and default-file changes refresh unedited inherited values while preserving
explicit edits. Reviewed source/default/file identities bind queue and invocation;
file-owned values are frozen during the actual numerical call. New flat sessions
stay strict; only identified old GUI sessions translate old inheritance sentinels
and unambiguous aliases. Reports retain effective options and provenance.


### Research workbench controls

Public example options have one draft owner. Editing creates an explicit patch;
Reset removes that key. Enumerated scalar values use typed dropdowns, enum rows
use lists, and structured values remain validated data. Do not add Use switches,
quick numerical presets or duplicate GUI options for a public parameter.
`plotTimes` selects explicit observation nodes; `plotInterval` selects a regular
interval including the simulation endpoints. They cannot both be nonempty. The
GUI displays the effective time interval; sampling cannot change numerical steps
or extend the simulation. FPS may pace presentation but must not drop retained
requested frames. Records distinguish requested, observed and
accepted support times; interpolated samples are never serialized as accepted
numerical states or checkpoints. Cache row/artist handles and update values;
source refresh must retain invalid drafts and block invocation until repaired.
