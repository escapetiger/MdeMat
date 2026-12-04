# 非均匀 Cartesian Grid 上的半拉格朗日 DG

本设计处理常速度输运

\[
\partial_t u+a\cdot\nabla u=0,\qquad a\in\mathbb R^d,
\]

其中空间网格为一至三维直边 Cartesian `data.mesh.Grid`，各轴允许任意严格递增的坐标。它扩展既有守恒弱交叠方法，不把 DG 转移替换为特征足点插值。变量速度、曲边单元和自适应特征追踪不属于本轮范围。版本保持 `1.0.0`。

## 数学对象与质量合同

设目标时刻为 \(t_+\)，历史时刻为 \(t_-\)，位移为

\[
\delta=a(t_+-t_-),\qquad u(t_+,x)=u(t_-,x-\delta).
\]

单元 \(K\) 上使用实际有限元空间的局部基 \(\phi_{K,i}\)，表示为
\(u_h|_K=\sum_i U_{K,i}\phi_{K,i}\)。定义

\[
\begin{aligned}
(M_K)_{ij}&=\int_K\overline{\phi_{K,i}(x)}\phi_{K,j}(x)\,dx,\\
(B_{KJ})_{ij}&=\int_{K\cap(J+\delta)}
\overline{\phi_{K,i}(x)}\phi_{J,j}(x-\delta)\,dx,\\
T_{KJ}&=M_K^{-1}B_{KJ}.
\end{aligned}
\]

周期边界的交叠包含必要的周期像。规定入流边界时，域外特征贡献构成载荷 \(q_K\)，最终更新是

\[
U_K^+=\sum_J T_{KJ}U_J^-+b_K,\qquad b_K=M_K^{-1}q_K.
\]

`SemiLagrangianAssembly.assembleGridMatrix` 与原物理凸交叠阶段返回已经除质量的 \(T\)；同一时刻返回单位矩阵。原均匀 compiled expansion 快路径仍返回参考交叠 moments，同一时刻返回参考 Gram。`custom.sldg.transferEquation` 通过 `transfer(t,t)` 取得该路径的左质量，通过 `transfer(to,from)` 取得其历史贡献，structured DAE 方法再执行一致的质量求解。因此比较两条路径时应比较

```matlab
Tcartesian = explicitAssembly.assembleMatrix(a,to,from);
Mreference = uniformAssembly.assembleMatrix(a,to,to);
Breference = uniformAssembly.assembleMatrix(a,to,from);
% Tcartesian 与 Mreference \ Breference 表示相同的系数转移。
```

不能直接比较两条路径返回的原始矩阵，也不能对已经归一化的 `Tcartesian` 再除一次有限元质量。两时刻参数的顺序始终是目标、历史；反向时间使用同一公式。

## 非均匀单元与实际物理 dual

每轴单元区间由原始轴坐标定义。对 centered reference expansion，有

\[
x=c_K+h_K\odot\xi_K,\qquad
\xi_K=(x-c_K)\oslash h_K,\qquad
\xi_J=(x-\delta-c_J)\oslash h_J.
\]

非均匀网格上通常 \(h_K\ne h_J\)，不能复用同一个参考坐标或按统一整数邻元位移寻找来源。一般有限元 recipe 使用 `Space.cellGeometry` 声明的参考域及仿射映射，实际代码通过 `Element.tabulateCell` 取得基函数。Hermite 等单元的导数 dual 具有物理单位，其基变换可以依赖单元几何；即使空间指定为 `L2`，也不能假定所有单元共用同一份参考基或参考质量。

质量与交叠积分使用一致的网格映射。`Grid.uniform` 保存已认证的 affine spacing，不能用舍入后顶点的差重新定义该 spacing；`Grid({axes})` 则保留显式坐标。坐标平移或强 grading 的回归需要同时检验常数、积分权重及质量，而不仅比较矩阵尺寸。

Grid 的轴一最快，自由度局部行在单元内连续：

\[
\operatorname{cellId}=1+\sum_{r=1}^d(i_r-1)\prod_{s<r}n_s,
\qquad \operatorname{dofId}=(\operatorname{cellId}-1)n_\ell+j.
\]

二维常数元的张量参考是 `kron(Ty,Tx)`。高阶元素继续保留各自的局部模式或 dual 排序，不按名称推断张量系数顺序。

## 区间搜索与矩形积分

`cartesianTransfer` 对每轴的两个有序、不重叠区间分区使用双指针扫描。每个正测度交叠记录目标区间、源区间、交叠端点和周期平移，随后按目标区间组织成连续邻接段。一个扫描只推进当前结束较早的区间；端点相等时同时推进。零长度接触不产生积分块。

周期位移先对每轴周期 \(L_r\) 约化到半周期范围，只需相邻周期像。每轴扫描后取各方向交叠的 Cartesian 组合，即实际矩形交叠。设每轴单元数为 \(n_r\)，实际多维交叠块数为 \(P\)，搜索和组合的工作量为

\[
O\!\left(\sum_r n_r+N_{\rm cells}+P\right).
\]

这不包含单元几何构造、有限元 tabulation、局部质量分解及输出稀疏装配的成本。对固定维数的两个分区，正测度交叠数本身受到分区大小限制。这里没有无序、相互重叠且动态插删的区间集合，也没有随机在线查询，因而不引入泛化 interval-tree 类型。若将来出现不同查询模型，再按真实负载选择二分搜索或树结构。

每个交叠矩形使用 tensor Gauss 规则，节点始终位于同一个源单元的光滑片段内。若局部多项式逐坐标最高次数不超过 \(p\)，乘积逐坐标次数不超过 \(2p\)，每轴 \(p+1\) 个 Gauss 节点足够。实现按元素声明的 `EmbeddedSuperdegree` 选择规则，并通过真实物理 tabulation 保留 recipe 的变换。质量矩阵采用 Cholesky 求解，不显式求逆。

每次调用内共享单元几何，交叠矩阵通过有预算的 COO 装配形成原生 sparse。局部工作区预算不等于整个 MATLAB 进程的峰值，也不包含最终 sparse 输出和所有网格几何的总存储。当前没有跨调用残留的基函数或质量缓存；优化此处必须先明确元素身份、可变参数及派生阶段的失效合同。

## 边界、阶段与接受一致性

非周期矩阵只积分域内源单元。入流向量继续使用 `assemblePolytopeVector`：沿 \(x-s\delta\) 寻找首个穿壁参数 \(s\in[0,1]\)，边界时间为

\[
t_b=t_+-s(t_+-t_-).
\]

多维角落中，首个壁面的分区可能由斜线或斜平面分隔；用一个矩形规则替代这些分区会改变边界数据及其实际时刻。因此矩阵采用矩形专路径，不意味着入流载荷也能机械改用矩形积分。

`SemiLagrangianAssembly` 保留真实的 protected 数学阶段：`assembleGridMatrix`、`assemblePolytopeMatrix`、`assemblePolytopeVector`，以及均匀 compiled 路径的 clipping/边界阶段。专用格式可以继承并修改实际阶段。公共入口仍负责有限候选验证、状态提交、失败回滚和重入保护，`VolumePieces.Mode` 只描述最近成功阶段，不是缓存有效性的证明。

## 用户接口与算例

任意显式非均匀轴直接使用已有数据结构：

```matlab
mesh = mdemat.data.mesh.Grid({[0,.03,.2,.65,1],[0,.1,.45,1]});
element = mdemat.common.fem.orthotopeExpansion(2,2);
space = mdemat.common.fem.Space(mesh,element);
assembly = mdemat.custom.sldg.SemiLagrangianAssembly(space,'periodic');
T = assembly.assembleMatrix([.7;-.3],.1,0);
```

已有 hyperbolic 算例保留问题划分，增加 `meshGrading`，不为同一问题另造一组求解器专属算例：

```matlab
result = transportStudy(boundary="periodic",method="sldg",dimension=2, ...
    meshType="structured",meshGrading=[1.4,1.8], ...
    degree=2,resolution=[8,8],levels=3,plot=false);
```

`meshGrading=gamma` 通过每轴映射
\(x_i=l+(u-l)(i/n)^\gamma\) 构造可重复网格；标量作用于所有轴，也可每轴指定。`1` 保持原 affine Grid。非单位 grading 当前仅适用于 `structured`，与 `unstructured` 组合会明确报错。过强 grading 若使浮点坐标无法保持严格递增，也会明确拒绝。收敛研究通过现有 `refineMesh` 细分原区间，保留非均匀分区形状。高级研究仍可直接传入 `Grid({axes})` 构造的空间。

## 验证与性能依据

`TestSldgOverlapOracles` 保留独立区间长度 oracle。`TestSldgCartesianTransfer` 覆盖高阶 recipe 与原凸裁剪比较、modal/P/Q/nodal、物理 Hermite dual、周期长位移、正反时间、首次入流、实际 protected 阶段、回滚和完整应用历史。需要保持的数学性质包括

\[
T\mathbf 1_h=\mathbf 1_h,\qquad
\ell^T T=\ell^T,\qquad
\|TU\|_M\le\|U\|_M
\]

的周期版本，以及带解析入流的多项式再现。这里 \(\mathbf 1_h\) 是常函数的实际系数，不能假定 nodal、modal 和导数 dual 都是全一向量；\(\ell\) 是实际空间的积分权重。

历史 AABB 候选索引曾因完整装配无实测收益而撤回，见 [性能审查](../performance-audit.md)。本次改变交叠积分本身，但仍须使用相同输入、独立 oracle、完整公共装配和可重复计时评估，不从搜索复杂度推导整体提速倍数。`profile` 用来定位成本，仪器化时间不能充当加速比；`whos` 输出大小也不能充当进程峰值内存。最终测量及源码身份以当前验收证据为准，本设计不预先宣称性能收益。

本轮完整验证、真实算例导出、独立安装与源码身份见[统一验收](../../outputs/checks/sldg-nonuniform-summary.json)，完整装配原始计时见[性能说明](../performance.md)。中间失败与旧计划按[剪枝索引](../../outputs/checks/sldg-nonuniform-pruning.json)保存为可恢复归档。
