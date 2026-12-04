# FEM 制造解、误差表与混合稳定性验证

本页说明可执行验证的数学定义和输出合同，不预先宣称任何算例通过。
实际结论应引用本次源码对应的 JSON、精确表导出和测试记录。

数值研究由 [`mdemat.application.femConvergence`](../../toolbox/+mdemat/+application/femConvergence.m)
持有：它选择网格、解析数据和真实 application 求解入口。
[`verifyFemConvergence`](../../buildUtilities/verifyFemConvergence.m) 收集结果并可显式写 JSON；
源码验收 fixture [`femConvergenceExample`](../../tests/helpers/methodDemos/fem/femConvergenceExample.m) 默认安静、不写文件，
只在显式 `outputDirectory` 非空时调用现有 `utils.io.writeTables` 导出 CSV 与精确 primitive table 记录。
该 fixture 不属于应用 GUI 或安装版用户入口；安装用户需要具名诊断时直接调用上述 application API。
泛型误差和观测阶仍分别使用 `utils.analyze.weightedError`、`convergenceRates`。

## 制造问题与 29 个代表性算例

空间域为单位区间、单位方形或单位立方体。三角形和四面体采用规则的相容单纯形剖分；
Grid 使用轴对齐仿射单元。这里的代表性收敛表与逐 family/cell/order 的完整局部元验收矩阵分开。

| 算例 ID | 实际问题和入口 |
|---|---|
| `cg_triangle_p1`…`p4`、`cg_quadrilateral_p1`…`p4` | `solveConformingPoisson`，8 个 H1 Pp/Qp 算例 |
| `cr_triangle` | `solveNonconformingPoisson`，CR 的真实离散解 |
| `hermite_interval` | `solveBiharmonic`，一维 Hermite 梁 |
| `morley_triangle`、`bell_triangle`、`argyris_triangle`、`bfs_quadrilateral` | `solveBiharmonic`，完整 Hessian 板形式 |
| `rt_triangle_k0/1`、`rt_quadrilateral_k0/1`、`bdm_triangle_p1/2` | `solveMixedPoisson`，6 个稳定 flux/pressure 配对 |
| `n1_triangle_k0/1`、`n1_quadrilateral_k0/1`、`n2_triangle_p1/2` | `solveCurlCurl`，6 个正移位 H(curl) 问题 |
| `cg_tetrahedron_p1`、`rt_tetrahedron_k0`、`n1_tetrahedron_k0` | 三维 P1、RT0、N1(k=0) 控制算例 |

### 标量 Poisson、梁和板

令 \(s_d(x)=\prod_{j=1}^d\sin(\pi x_j)\)。CG 和 CR 求解

\[
-\Delta u=d\pi^2s_d,\qquad u|_{\partial\Omega}=0,\qquad u=s_d.
\tag{V1}
\]

梁使用 \(a(x)=x^2(1-x)^2\)，故 \(u=a\)、\(u''''=24\)，端点夹持数据为零。
二维板使用 \(u=a(x)a(y)\)，源项为

\[
f=24\{a(x)+a(y)\}+2a''(x)a''(y),\qquad
 a''(x)=2-12x+12x^2.
\tag{V2}
\]

板求解器实际装配 \(\sum_K\int_K\overline{D^2v}:D^2u\)，并施加零值、零法向导数的夹持 trace。
Morley 的形式和误差采用 broken Hessian；没有将其替换为 Laplacian 乘积。

### 混合 Poisson

解析 pressure、flux 和源项为

\[
p=s_d,\qquad \sigma=-\nabla p,\qquad \operatorname{div}\sigma=d\pi^2s_d.
\tag{V3}
\]

实际 PDE 采用 \(\kappa=I\)，所有外面弱施加零 pressure。RTk 配 DG Pk/Qk，BDMp 配 DG P(p−1)。
表中的 pressure 和 flux 来自完整鞍点系统；没有用局部后处理替换实际 pressure 解。
向量 canonical 矩插值另行测量，不能以插值误差代替 PDE 解误差。

### 正移位 curl-curl

二维取

\[
u=(\sin\pi y,\sin\pi x),\qquad
\operatorname{curl}u=\pi(\cos\pi x-\cos\pi y),\qquad
f=(\pi^2+1)u.
\tag{V4}
\]

三维控制取

\[
u=(\sin\pi y\sin\pi z,0,0),\qquad
f=(2\pi^2+1)u.
\tag{V5}
\]

两者均无散度、具有零切向 trace。求解器使用 \(\mu^{-1}=I\)、\(\alpha=1\)：
\(\int\overline{\operatorname{curl}v}\cdot\operatorname{curl}u+\bar v\cdot u=\int\bar v\cdot f\)。
这是正移位验证问题，不包含无移位 curl 核的 gauge 求解或完整 Maxwell 模型。

## 物理误差、观测阶与接受规则

若 \(W_{qK}\) 已含物理测度，统一误差为

\[
\|e\|_0^2=\sum_{K,q}W_{qK}\sum_\alpha|e_\alpha(x_{qK})|^2.
\tag{V6}
\]

`H1`、`H2` 列分别是梯度和完整 Hessian 的误差半范数；非协调元使用 broken 半范数。
Hessian 的两个 Cartesian 轴都参与求和，混合导数没有丢失其 Frobenius 权重。
`Hdiv=hypot(FluxL2,Divergence)`，`Hcurl=hypot(L2,Curl)`。

| 空间 | 本研究要求的渐近阶 |
|---|---|
| H1 Pp/Qp | L2：p+1；H1：p |
| CR | L2：2；broken H1：1 |
| Hermite、BFS | L2/H1/H2：4/3/2 |
| Morley | L2/broken H1/broken H2：2/2/1 |
| Bell | L2/H1/H2：5/4/3 |
| Argyris | L2/H1/H2：6/5/4 |
| RTk | flux L2、div、H(div)、实际 pressure：至少 k+1；插值另测 L2/div |
| BDMp | flux L2：至少 p+1；div、H(div)、实际 pressure：至少 p；插值另测 L2/div |
| N1k | PDE L2/curl/H(curl)：至少 k+1；插值 L2/curl 另测 |
| N2p | PDE curl/H(curl)：至少 p；插值 L2：p+1、curl：p；PDE L2 只报告实际阶，不借用插值的 p+1 断言 |

这些目标采用 [基础元合同 E5](../design/fem-elements.md#e5-测试误差和接受门槛) 的光滑解、形状正则、
相应 primal/dual 正则性及充分求积／线性精度假设，不是任意域、奇异解或任意网格的误差定理。

物理尺度为 \(h=\sqrt d/n\)，相邻观测阶为

\[
r_i=\frac{\log(E_{i-1}/E_i)}{\log(h_{i-1}/h_i)}.
\tag{V7}
\]

最后两个网格区间的观测阶均须达到目标阶减 0.25。
无定义或非有限观测阶不能算通过。当前默认初始分辨率如下：

- 二维 CG、板和向量算例：`[2,4,8]`；CR 和 Hermite：`[4,8,16]`。
- `levels3D=[]` 自动选择 CG P1 的 `[4,6,8]` 和 RT/N1 的 `[2,3,4]`。
  CG 的 n=2、3 网格对该正弦解仍处于前渐近区；选取三个更细尺度避免为获得两个有效区间直接升到 n=16。
- 非空 `levels3D` 显式覆盖所有三维控制算例。每个 case 保存 `InitialResolutions`、`ResolvedResolutions`。

若只有观测阶尚未达标且所有数值步骤成功，默认最多追加两次分辨率加倍。它不会删除粗层失败、降低目标或提高预算。
默认总 DoF 预算为 12000，混合受约束 pressure 特征问题预算为 2500；超限作为明确失败记录。
所有基础层和其它 case 仍继续收集。`Measurements.Status` 只表示该层数值步骤是否完成；
收敛接受结论应读 `Summary.Status` 和其 `Reason`。

每行保存 degree convention、内嵌次数、h、单元数、DoF、物理误差、局部阶、求积次数、线性容差和实际残差。
默认求积次数至少为 `max(12,2*EmbeddedSuperdegree+6)`，板至少为 16；插值规则次数也单独保存。
三角函数数据不被宣称由有限次数规则普遍精确积分，小线性残差也不能代替独立的物理误差。

## 混合 inf-sup 的独立伴随配对检验

该检验与 V3 的弱 pressure 边界 PDE 分开：取齐次法向 trace 的 flux 子空间和物理零均值的 pressure 子空间。
令 \(P_\sigma,P_p\) 为现有约束构造器给出的稀疏延拓矩阵，\(D_{ij}=\int\bar q_i\operatorname{div}\tau_j\)。定义

\[
\begin{aligned}
D_0&=P_p^*DP_\sigma,\\
M_{\sigma,0}&=P_\sigma^*M_\sigma P_\sigma,\qquad
M_{p,0}=P_p^*M_pP_p,\\
H_0&=M_{\sigma,0}+D_0^*M_{p,0}^{-1}D_0,\\
\beta_h^2&=\lambda_{\min}\left(D_0H_0^{-1}D_0^*,M_{p,0}\right).
\end{aligned}
\tag{V8}
\]

这里 div 像落在所配 pressure 空间内，因此 V8 使用真实 H(div) 与 L2 范数。
pressure 均值行来自实际 basis integral vector，不假定常数是首系数；对应的常数 pressure 核已在物理零均值空间中删除。
不额外丢弃小特征值，也不把原始 D 的最小奇异值称为 inf-sup 常数。

实现见 `application.femConvergence` 的 `mixedInfSup`：小问题用完整广义特征值，大问题用带固定初向量的 `eigs`。
每行保存 \(\beta_h\)、受约束维数和广义特征残差。当前数值 guard 要求正的已解析特征值、残差不超过 `1e-7`，
并在已测细化层上检查最小 beta 大于 0.1、末层不少于首层的一半。
这些是有限样本的稳定性佐证，不是对所有 h 或所有合法几何的稳定性证明。

## 执行和精确导出

从源码根目录运行完整研究并保留所有失败诊断：

```matlab
setupMdeMat
addpath('buildUtilities')
report = verifyFemConvergence( ...
    outputFile="outputs/checks/fem-convergence.json", failOnFailure=false);
```

只做具名诊断时，已安装的 application 入口也可直接调用：

```matlab
report = mdemat.application.femConvergence( ...
    caseIds=["cg_quadrilateral_p1","rt_triangle_k0","n1_triangle_k0"]);
```

`Passed` 只针对所选 case；只有 `FullCatalogPassed` 才表示 29 个代表性 case 全部接受。
JSON 中的 `null` 可对应不适用的误差／目标或未定义观测阶，应结合状态和失败字段解释。
`failOnFailure=false` 不把失败变成通过。验证 wrapper 即使最终抛错，也会先写入显式请求的 JSON。

对已经返回的表，可直接导出而不重新求解：

```matlab
manifest = mdemat.utils.io.writeTables("fem-convergence-output", report.Tables, ...
    prefix="fem_convergence", createDirectory=true, overwrite=false);
[tables, exportManifest] = mdemat.utils.io.readTables(manifest.ManifestFile);
```

源码 checkout 也可运行带显式输出路径的验收 fixture；它不随应用目录分发：

```matlab
addpath('tests/helpers/methodDemos/fem')
result = femConvergenceExample(outputDirectory="fem-convergence-output", ...
    overwrite=false,failOnFailure=false);
report = result.Report;
manifest = result.Manifest;
```

CSV 是可读视图；配套 primitive table 记录和最终 manifest 用于精确恢复列类型、NaN、元数据和表内容。
默认源码 fixture 不会创建目录、文件或图形。有限元族按所选网格的真实参考单元运行；不兼容的显式 caseIds 会拒绝，不能将三角元的对偶强制套在四边形上。
