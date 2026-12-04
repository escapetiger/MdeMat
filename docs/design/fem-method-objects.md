# FEM 方法对象与实际数学阶段

本页描述有限元的数学对象、真实方法阶段、缓存和持久化边界。

## 有限元族与数据

一个有限元包含参考区域、有限维候选空间和一组对偶泛函。方法类决定如何构造、映射并对偶化这些候选；`Recipe` 是可持久化的纯数值定义，不代替实际方法对象。

```text
common.fem.Element                       所有者与显式表示入口
└─ element.RecipeElement                  原生多项式候选族
   ├─ LagrangeElement / ModalElement
   ├─ CrouzeixRaviartElement / HermiteElement
   ├─ BognerFoxSchmitElement / MorleyElement / BellElement / ArgyrisElement
   ├─ HdivElement
   │  └─ RaviartThomasElement / BrezziDouglasMariniElement
   └─ HcurlElement
      └─ NedelecFirstElement / NedelecSecondElement
└─ element.ExpansionElement               显式基与系数泛函
   └─ ModalExpansionElement / NodalExpansionElement
```

阶数、单元类型和对偶变体由构造参数给定；不为每个阶数建立子类。现有的元族、物理对偶、Piola 符号、自由度编号和精度范围保留。小写构造函数（例如 `lagrangeElement`、`orthotopeExpansion`）只是返回具体方法的便利入口；继承扩展直接使用 `common.fem.element` 中的类型。类型和构造函数放在不同命名空间，避免 Windows 仅大小写不同的文件名冲突。

```matlab
mesh = mdemat.data.mesh.Grid({[0,.2,.7,1]});
element = mdemat.common.fem.element.LagrangeElement("interval",2);
space = mdemat.common.fem.Space(mesh,element);
form = mdemat.common.fem.StiffnessForm(space);
A = form.assemble();
```

`Space` 保留网格、实体编号与系数布局的不变量；不建立第二套 Space/State。局部权重、多项式求值、积分规则、原始对偶泛函、约束消元和 gather/scatter 继续使用函数。

## Element 的真实阶段

设仿射映射 \(x=b+J\xi\)，物理候选函数为 \(q\)，实际物理对偶为 \(N_i\)。

\[
 D_{ij}=N_i(q_j),\qquad DT=I,\qquad\Phi=T^{\mathsf T}q.
\]

Bell 额外满足 \(CT=0\)，其中 C 表示边法向导数的约束。`Element.tabulateCell` 是不可替换的接受边界：先检查几何，再调用真实阶段，最后验证所有物理表、对偶残差及参数一致性。所有 `cellTabulation` 消费者都经过实际对象。

| 可覆写 protected 阶段 | 数学职责 |
|---|---|
| `referenceCandidates(xi,order)` | 候选值、梯度、Hessian，轴为 candidate × value × derivative axes × point |
| `candidateMap(geometry)` | identity、保留 det(J) 符号的 H(div) Piola 或 H(curl) Piola |
| `candidateTabulation(geometry,xi,order)` | 参考候选到物理候选的映射 |
| `evaluateDofs(geometry,field,ids)` | 实际局部物理对偶，返回 selected-dual × field |
| `dualSystem(geometry)` / `constraintMatrix(geometry)` | 实际 D 与必要的 C |
| `constructTransform(D,C)` | 求解对偶系统；父类仍独立检查原始、未缩放残差 |
| `validateCellGeometry(geometry)` | 方法特有能力限制（例如 BFS 轴向矩形），父类先强制检查非退化仿射 J |
| `sampleFunctionals(samples)` | 显式模态矩或节点采样 |
| `factorCoefficientSystem(A,kind)` / `applyCoefficientFactor(factor,F,kind)` | 显式 Mass/Design 系数解算的分解与作用 |
| `algorithmVersion()` / `elementParameters()` | 实际类型版本及纯数学参数身份 |

父类的 `tabulateCell`、`applyDofs` 和 `coefficientSamples` 验证轴、有限性和参数稳定性，不能由专用方法绕过。Bell 的约束通过其实际 `constraintMatrix` 阶段进入，BFS 的几何限制通过其实际 `validateCellGeometry` 阶段进入；具体族执行不再按这些族名称分支。Recipe/Hdiv/Hcurl 是抽象族；保留的根 Element 数值导入按显式数值定义解释其映射。高于二阶的显式参考导数通过 `referenceDerivative` 保留原 API。

例如修改对偶为 \(N_i^{s}=sN_i\)，则实际基变为 \(\Phi_i^{s}=\Phi_i/s\)，系数变为 \(c_i^{s}=s c_i\)，物理函数保持相同。覆写 `evaluateDofs` 后，插值、边界数据、单元表和双线性型必须共同体现这一变化；测试直接验证这些消费者，不只检查类名。

## 缓存与显式数值数据

- 原生物理对偶变换由 Element 自己管理，键包含真实类型、声明参数、纯 Recipe 和精确几何；未知派生方法默认以完整 geometry 作键，包含绝对 Origin、实体身份等输入。只有精确内置类型使用已证明平移不变的紧凑键；`isa` 不能让派生类继承这项缓存假设。最多保存 64 个几何，不使用舍入坐标或跨对象全局缓存。
- 参考表只保存一个不超过 8 MiB 的已验证表；失败候选不会覆盖有效表。
- 显式 Volume/Flux 在构造时复制；公开 getter 返回分离的同类型 Integrator。外部句柄不会改变已声明 Mass/Design 所对应的积分。
- `volumeData`/`fluxData` 返回 MATLAB 数值记录，`sampleMoments` 使用所有者的真实表；高频消费者无需复制 Integrator。
- 显式基的实际参考阶段在子类构造完成后延迟生成 Volume/Flux，并将完整候选一起发布。
- Mass/Design 仍是调用者明确声明的系数算子。修改算子会清除相应分解；声明方法参数变化也会使缓存失效。派生类若改变基归一化，必须同时声明正确的 Mass/Design，父类不猜测数学含义。
- 系数求解禁止重入和运行中替换系数算子；只有有限、轴正确且参数身份不变的结果才发布分解缓存。

## 双线性型族

`BilinearForm` 管理空间、局部预算、已验证积分规则、稀疏装配、矩阵作用、共轭转置作用及报告提交。具体方法实现真实的 `localMatrix`，而非仅返回一个字符串选择器。

| 具体方法 | 局部弱形式 |
|---|---|
| `MassForm` | \(\int_K\overline v^{\mathsf T}Cu\,dx\) |
| `StiffnessForm` | \(\int_K\nabla\overline v^{\mathsf T}C\nabla u+\overline v Ru\,dx\) |
| `DivergenceForm` | \(\int_K\overline v\,c\,\operatorname{div}u\,dx\) |
| `CurlCurlForm` | \(\int_K\overline{\operatorname{curl}v}^{\mathsf T}C\operatorname{curl}u\,dx\) |
| `HessianForm` | \(\int_K\nabla^2\overline v:C:\nabla^2u\,dx\) |
| `BoundaryMassForm` | \(\int_\Gamma\overline{\operatorname{tr}v}^{\mathsf T}C\operatorname{tr}u\,ds\) |

实际阶段包括 `buildQuadrature`、`tabulatePair`、`coefficientValues`、`reactionValues`、`localMatrix` 和 `localContribution`。BoundaryMassForm 的单元是 exterior facet，采用真实表面权重，不再次乘体积 Jacobian。其 `traceValues` 可对 value/normal/tangential 做真实阶段特化。

对局部矩阵 \(A_K\)，共同所有者使用

\[
 A=\sum_K E_{t,K}^{\mathsf T}A_KE_{u,K},\quad
 Ax=\sum_K E_{t,K}^{\mathsf T}A_K(E_{u,K}x),\quad
 A^*x=\sum_K E_{u,K}^{\mathsf T}A_K^*(E_{t,K}x).
\]

三条路径调用同一个实际 `localMatrix`；测试使用复系数验证 Hermitian adjoint。`assemble*`/`apply*` 便利函数也构造这些方法，不保留原 `internal.volumeForm`/`boundaryForm` 数学执行核。独立源项积分 `assembleLoad`/`boundaryLoad` 继续函数化。

Form 不缓存系数回调或局部矩阵；每次运行重新采样。积分规则键包含实际 Form 与两个实际 Element 的数学身份、区域和积分阶数。局部矩阵轴、有限性、DOF 索引和预算由父类检查。失败保留上一份成功 `LastReport` 并设置 `Status="FAILED"`；恢复后可重跑。报告以 `Units` 和 `UnitKind` 区分 cell/facet。只缓存有效积分规则，参数变化时按身份重新构造。

## 持久化与应用组合

`describeSpace` 的 schema 5 保存实际类型、版本、纯参数和数学数据；不保存工作缓存或可执行类名回调。恢复内置类型使用固定、有限构造分派；schema 由 owning codec 显式校验，不能由发布版号推断。

未知派生类型必须提供实际可信 `prototype`，且类型、版本、参数和完整数学表示匹配。`restoreSpace(record,prototype=actual)` 返回这个调用者实例，不复制或降为父类；如需独立对象，由调用者先构造独立 prototype。保存的类型名不会交给 `feval` 或 `str2func`。

应用层保留实际 Form 与 LinearSolver 实例并调用其真实阶段。`internal.solveConstrained(A,b,c,tol,G,means,solver)` 的可选第七参数接受实际线性方法，仍检查原自由残差、边界约束和规范条件；未提供时使用 Direct。完整 PDE 求解仍属于 application。

## 验证范围

相关测试验证外部积分器别名、所有具体族恢复、对偶特化传播、坏变换缓存回滚、真实 localMatrix 传播、显式展开阶段、表面共轭作用及位置依赖 L2 对偶在平移单元上的独立闭式 oracle。原有 76 元族接受矩阵、29 收敛案例、预算、编号、commuting、原应用和持久化断言保持要求。测试与数值验收必须实际执行；本文不替代运行结果。
