# 辐射输运的宏微 DG

`MmDgScheme` 表达的模型族为

$$
\varepsilon^{s_t}\partial_tf+v\cdot\nabla_x f
=\varepsilon^{s_s}\sigma_s(E\rho-f)
-\varepsilon^{s_a}\sigma_af+\varepsilon^{s_a}q,
\quad\rho=\int_Vf\,dv,\quad\int_VE\,dv=1. \tag{R1}
$$

`timeScale/scatteringScale/absorptionScale` 分别是 $s_t,s_s,s_a$；当前源项使用与吸收相同的尺度。`scattering/absorption=[]` 省略对应项，`source=[]` 省略源项。纯离散速度的散射使用 `Config.E` 与速度积分权，因此必须选择与离散速度测度一致的归一化。空间及速度降维后的测度不能混用。

## 表示与投影

设宏基数 $m$、微速度自由度 $n$，宏 Gram 矩阵为 $M_U$，两侧缩放权为
$D_\ell=\operatorname{diag}(\ell_i)$、$D_r=\operatorname{diag}(r_j)$。
将 $U(x),G(x)$ 视为空间位置处的行向量，通用数据状态的表示为

$$
C_U(x)=M_U^{-1}D_\ell U(x)^T,\qquad
f_h(x,v)=\phi(v)^T C_U(x)+\psi(v)^T D_rG(x)^T. \tag{R2}
$$

`Dofs.U` 为 `Nx × m` 的缩放宏矩，`Dofs.G` 为 `Nx × n` 的微基展开系数，二者不是同一种坐标。
`macroImpl` 按 `U=(Mass*C).'` 再除以左侧分量权产生 U；重构必须反向先乘回权，再求解 `Mass*C=moments`。
空权向量视为单位权。`setDecomposition('')` 取零指数，`partial` 取 `[0,1,...,1]`，
`full` 采用 `Levels`；`setScaling(epsilon)` 将 $\ell_i,r_j$ 设为对应的 $\varepsilon^{p_i}$。
在当前 PDE 核支持的 $M_U=I$ 情形，R2 简化为
$\sum_i\ell_iU_i\phi_i+\sum_jr_jG_j\psi_j$。

`distribution`、`kineticReconstruct` 的纯宏/混合分支，以及两个流出迹分支，
统一调用私有 `macroCoefficients`：`LhsWeight.*moments` → `VDisc.Lhs.solveMoments` → `VDisc.Lhs.eval`。
微侧仍通过 `VDisc.evalRhs` 应用右权。通用 `custom.kinetic.WeightedSumSpace.evalLhs` 的输入始终是展开系数，
不能把 U 宏矩直接交给它；也不能在非对角 $M_U$ 求逆后才施加 $D_\ell$，两者一般不交换。
前向重构支持零权及带符号/复数权；逆向拟合要除回权，零权有明确拒绝。
混合拟合的微残差为原函数在微节点的值减去宏重构；不同积分规则不自动保证离散微残差的每个宏矩均为机器零。

`refine` 仅细化空间，保留 `Levels/Decomposition` 和当前两侧权值，新 DOFs 仍为空。
细化状态创建独立的 `custom.kinetic.WeightedSumSpace`，其空间绑定可以共享，缩放权不共享；修改细网格的 epsilon 不会改写粗状态。
`copy` 同样独立持有可变权。记录保存 U 宏矩、G 系数与权，不做隐式坐标转换。

`MacroMicroState.density` 分别在每个 summand 自己的物理角积分规则上计算线性泛函，再相加。
角模态工厂的 `Projection.Weights` 对应 $1/E$ 内积，计算密度时乘回 `Basis.Rhs.eval(nodes).^2=E(nodes)`；
节点工厂使用物理积分权。记两侧节点和物理权为 $(v_q^U,\omega_q^U)$、$(v_q^G,\omega_q^G)$，
实际 summand 权为 $\ell_i,r_j$，则

$$
a_i=\sum_q\omega_q^U\phi_i(v_q^U),\qquad
b_j=\sum_q\omega_q^G\psi_j(v_q^G),\qquad
\widehat a=M_U^{-T}a,\qquad
\rho_h(x)=\sum_i\ell_i\widehat a_iU_i(x)+\sum_jr_jb_jG_j(x). \tag{R2a}
$$

`angularDensityMoments` 使用各自缓存的基值与物理权。`density` 对宏侧先取 `aDual=Mass.'\a`，
再形成空间系数列 `U*(LhsWeight.*aDual)+G*(RhsWeight.*b)`，最后调用一次 `XDisc.eval`。
这里使用普通转置，保留复数编码矩阵下积分的线性定义；空权向量按单位权处理。
它包含非正交微残差的密度矩，支持仅有一个 summand、零权、带符号或复数权，不依赖 `Dofs.F` 缓存，
也不构造额外的空间点数乘速度点数分布数组。
两个规则对宏积分同样精确时，R2a 与同点总分布的微规则积分一致；欠分辨时两者可以不同。
例如 `nu=6,nv=4` 的宏 $\cos(4\theta)$ 模态在自己的宏规则中积分为零，在四个带 `pi/6` 偏移的微点上却混叠为常数。
不能为统一采样而把已充分分辨的宏密度降采样到这些微点。微 summand 继续使用其原生离散积分，
因此 R2a 是明确的分量积分规则之和，不作为任意 RBF 连续扩张的精确积分证书。

设 `EU=VLhsBasisValues.'`，`EG=macroBasis.eval(vMicro).'`；$W_U=\operatorname{diag}(w_U)$，$W_G=\operatorname{diag}(w_G/E(v_G))$，$V_U^{(r)},V_G^{(r)}$ 是第 $r$ 个速度分量的对角矩阵。
令 $P=E_G^TW_G$、$\Pi=E_GP$，$S_{\rm top}$ 只保留最高宏层级，对应 `setFreeTransport` 中的局部变量 `S`。
`Pattern.freeTransport(:,:,r)` 的混合分块定义为

$$
\begin{aligned}
T_{UU}^{(r)}&=E_U^TW_UV_U^{(r)}E_U, &
T_{UG}^{(r)}&=S_{\rm top}PV_G^{(r)},\\
T_{GU}^{(r)}&=V_G^{(r)}E_G-E_GT_{UU}^{(r)}, &
T_{GG}^{(r)}&=\begin{cases}
(I-\Pi)V_G^{(r)},&\text{兼容的角积分规则},\\
(I-E_GS_{\rm top}P)V_G^{(r)},&\text{非协调的最高层级代数模型}.
\end{cases}
\end{aligned} \tag{R3}
$$

纯宏模式只使用 $T_{UU}$，纯微模式使用 $T_{GG}^{(r)}=V_G^{(r)}$。`setFreeTransport` 将绝对值小于 `1e-13` 的项设零；该阈值会改变极小耦合项。

`setFreeTransport` 同时检查原生 Gram 和速度三重矩：

$$
\delta_G=\|PE_G-I\|_F,\qquad
\delta_{V,r}=\|PV_G^{(r)}E_G-T_{UU}^{(r)}\|_F. \tag{R3c}
$$

容差随矩阵维数、浮点精度和相应矩阵范数缩放；实际残差与容差记录在
`Pattern.angularCompatibility` 的 `GramError/GramTolerance`、
`TransportMomentErrors/TransportMomentTolerances` 中。`Defined/Compatible/Closure`
分别说明是否适用、两组检查是否都通过，以及 `fullProjection/highestDegree/macroOnly/microOnly` 选择。
它们是初始化编译时的观察值；改写诊断字段不会重编译已经得到的数值算子。
仅 Gram 一致仍不足够：`nu=2,nv=3` 的 Gram 误差为舍入量级，而两个速度三重矩误差均为 $1/\sqrt2$，必须归入非协调模型。
这些浮点检查不是通用的连续精度或稳定性证明。

对兼容规则，$PE_G\simeq I$ 且 $PV_G^{(r)}E_G\simeq T_{UU}^{(r)}$，因此
$P(I-\Pi)\simeq0$、$PT_{GU}^{(r)}\simeq0$。在相应的零宏矩流入与体源投影下，
$PG=0$ 的初值应保持零宏矩至浮点误差。公共分解模式给所有微分量相同缩放指数；
R4 的行预缩放在乘回 $M^{-1}$ 后抵消，不改变这个投影恒等式。

对 `nu=6,nv=4/8` 等非协调组合，$E_GP$ 可以有大于一的特征值，不能把它当作正交投影作用于上风黏性。
这些组合使用最高层级代数模型，不截断或重新投影已有 $U/G$，不承诺完整微宏矩正交或连续角精度。
Gaussian 两组参数扫描并不自动构成协调角空间的加密序列，不能仅凭该扫描声称角向收敛阶。

连续速度乘法的低阶闭合可以使 $PVg=S_{\rm top}PVg$，但逐速度上风离散还含 $|v_j|$ 数值黏性。
一维 P0 周期网格上，它的第 $j$ 列作用为

$$
v_j\frac{g_{k+1,j}-g_{k-1,j}}{2h}
 +|v_j|\frac{2g_{k,j}-g_{k+1,j}-g_{k-1,j}}{2h}. \tag{R3a}
$$

第二项通常含低阶宏矩，不能仅凭连续速度乘法的闭合性质删除其投影。
因此兼容规则的微–微块对完整上风作用使用 $I-\Pi$；宏–微块仍采用 R3 的最高层级耦合。
`addFreeTransport` 和 `addBc` 使用同一 `Pattern.freeTransport`，体/内部通量与流入载荷同步使用所选闭合模型。
兼容分支的系数 $a_{ij}=(\delta_{ij}-\Pi_{ij})v_j$ 可以为负，但投影列的上风方向仍为物理速度 $v_j$：
`UpwindAssembly.assembleMatrix(a_ij,v_j)` 对第一参数线性，保留了投影后的逐速度通量。

四单元、$h=1/64$、圆周宏 3/微 16、原 `pi/6` 角偏移的独立检查采用
$G_k(v_j)=(-1)^{k_x}\cos(2\theta_j)$：初始宏矩为舍入量级，仅使用最高层级微投影会生成非零密度矩，
其导数由 $-(2/h)\sum_j\omega_j|\cos\theta_j|\cos(2\theta_j)$ 独立计算。
`TestRadiationProjectionContracts` 检查这一不变性、匹配的一维/二维周期与流入条件、
`partial/full` 缩放、一步演化、物理密度，以及欠分辨配置的能力边界。
`TestRadiationAngularCompatibility` 进一步以原 Gaussian P1 空间独立重构最高层级算子，
检查兼容 `nu=6,nv=16` 的 P1/P2 体源与流入微矩、三重矩假阳性、带权 $\cos(4\theta)$ 密度反例，
并用独立非对角复数编码矩阵检查宏矩、质量逆映射与零权的运算顺序。

## 行缩放与离散块

按 `[U(:);G(:)]` 排列 $W\in\mathbb C^{N_x(m+n)}$（实数据时为实数）。缩放前第 $i$ 行的幂次为

$$
e_{i,t}=s_t+p_i,\quad e_{i,j}=p_j\ (T_{ij}\ne0),\quad
e_{i,s}=s_s+p_i,\quad e_{i,a}=s_a+p_i. \tag{R4}
$$

零耦合和关闭项使用 $+\infty$；有宏密度时其散射幂次也设为 $+\infty$。每行减去有限最小值 $r_i=\min e_{i,*}$，仅在结构上启用的项计算 `epsilon.^(e-r)`，其余项直接保持零。这是方程行预缩放，不是额外物理项。

`epsilon` 须为有限正实数，公开尺度指数须为有限实数。结构掩码先于求幂确定，避免 $\varepsilon>1$ 时关闭项产生 $\infty\cdot0$。
没有有限行归一化指数、启用项出现 NaN 或负无穷指数时，抛出 `InvalidScalingExponent`；启用尺度溢出抛出
`UnrepresentableScaling`，质量尺度非有限或下溢为零抛出 `UnrepresentableMassScaling`，均使用 `mdemat:radiation:` 前缀。
非质量尺度的浮点下溢仍按零保留，维持既有小 $\varepsilon$ 语义。有限指数之差超出范围成为正无穷时，该项仍保持“启用”身份：
$\varepsilon=1$ 的尺度为一，不能误作关闭项；小于一时可下溢为零，大于一时明确报告溢出。
`TestRadiationScalingContracts` 以均匀守恒、$\varepsilon=2$ 的解析碰撞衰减、无效参数和这些范围边界检查该合同。

$$
M\dot W=L W+S(W,t),\quad
M_{ii}=\varepsilon^{e_{i,t}-r_i}I_{N_x}. \tag{R5}
$$

`addFreeTransport` 对宏–宏上三角、宏–微使用 $D_{12}^{(r)}$，宏–宏下三角和微–宏使用 $D_{21}^{(r)}$，系数均为 $-\varepsilon^{p_j-r_i}T_{ij}^{(r)}$。微–微块通过 `UpwindAssembly.assembleMatrix(a,v_j)` 构造。非周期且启用首个罚项时，还在宏对角块增加由 `D11`、模态奇偶性和 $T$ 决定的跳跃修正；`addFreeTransport` 中四个具名分区就是对应定位点，不能用一个统一的中心通量公式覆盖它们。

令 $C_s=\mathrm{multiplicationMatrix}(\mathrm{XDisc},\sigma_s)$、$C_a=\mathrm{multiplicationMatrix}(\mathrm{XDisc},\sigma_a)$。有宏密度时散射对第一宏密度模态为零，对其余模态加入 $-\varepsilon^{e_{i,s}-r_i}C_s$。纯微情形另加恢复密度的秩一速度耦合：

$$
(L_s)_{ij}=\varepsilon^{e_{i,s}-r_i}C_s
\big(Ew_j-\delta_{ij}\big),\qquad
(L_a)_{ii}=-\varepsilon^{e_{i,a}-r_i}C_a. \tag{R6}
$$

### 大算子的固定 bias 编译

R5 的 $L$ 表示完整数学线性算子。实现有两种等价的 ODE 分解：小问题保留完整数值属性
`L`、`F=[]`；大问题使用 `L=[]`，由已有 `F(W,t)` 返回完整线性作用。
空 `L` 不表示总输运被省略，也不把缺少 GG 的 cell 暴露为完整矩阵。
`Pattern.linearStorage.Representation` 分别为 `assembled/unitFieldAction`；它是编译诊断，不是另一个 Operator 接口。

对第 $j$ 个微速度，保持整个空间物理速度向量 $v_j$ 为上风 bias，定义

$$
D_{d,j}=\operatorname{Uw}(e_d,v_j),\qquad
\operatorname{Uw}(a,v_j)=\sum_{d=1}^{d_x}a_dD_{d,j}. \tag{R6a}
$$

这是固定 bias 时对 field 参数的线性性：体项与面系数对 $a$ 线性，面选择仅由
$\operatorname{sign}(v_j\cdot n_F)$ 决定。斜面网格也使用整个 $v_j$；
不能把 bias 改成 $e_d$、$a$，也不能在一般网格上只按各速度分量的符号合并算子。
纯零/部分零速度保留同一个面选择约定。R3 中所选的 `fullProjection/highestDegree` 闭合不变。

将 packed 候选拆成 $N_x\times(m+n)$ 的列数组，微部分记为 $G$。
直接使用已验证的 `Pattern.scaling`，令

$$
(C_d)_{ij}=T_{m+i,m+j}^{(d)}\,PS_{m+i,1+m+j},\qquad
(\mathrm{Work}_d)_{:,j}=D_{d,j}G_{:,j}.
$$

则完整微–微输运为

$$
F_{G,\mathrm{tr}}(G)=-\sum_d\mathrm{Work}_d C_d^T. \tag{R6b}
$$

`applyUnitFieldData` 使用普通转置 `.'`，不是复共轭转置。它保留复数候选的线性作用，
不把 $PS$ 再拆成两组 $\varepsilon$ 幂，以免重新引入 R4 已避免的中间溢出或关闭项污染。
每个启用的 $D_{d,j}G_j$ 只算一次；宏 UU/UG/GU 及奇偶性、jump penalty 的原始块保留，
不以一个新通量公式代替。微–微大块从未先行构造。

记微行的散射、吸收缩放列为 $r_s,r_a$，$w_E=E\,w_G$。碰撞部分仍为

$$
F_{G,\mathrm{col}}(G)
=-(C_sG)\operatorname{diag}(r_s)-(C_aG)\operatorname{diag}(r_a)
+\mathbf1_{m=0}(C_sGw_E)r_s^T. \tag{R6c}
$$

`addCollision(obj,state,skipMicro)` 每个原系数仍只装配一次；宏对角块与编译微作用共享其数值结果。
纯微重分配在输出行缩放，不能把非均匀 $r_s$ 错放到输入速度权上。
一维 symmetry 的三个微节点含零速度时，$\varepsilon=0.7$、各尺度指数为一给出
$r_s=(0.7,1,0.7)^T$、$w_E=(5/18,4/9,5/18)^T$；
`TestRadiationUnitFieldContracts` 用这一独立解析碰撞式检查非均匀行缩放。

`linearStorageEstimate` 在 GG 装配前按 DG 自身/面邻居的支持估计容量。
若角向潜在非零块数为 $b$，局部自由度为 $n_\ell$、单元数为 $N_e$、单元面数为 $n_F$，使用

$$
N_{\mathrm{nz}}^{\mathrm{upper}}
=b\min\{N_x^2,N_en_\ell^2(1+n_F)\},\qquad
B_{\mathrm{COO}}^{\mathrm{upper}}=32N_{\mathrm{nz}}^{\mathrm{upper}}+8\big(N_x(m+n)+1\big). \tag{R6d}
$$

潜在支持还保守包含宏对角 jump 和碰撞/纯微重分配。
`linearAssemblyMaxBytes` 是表示选择策略，实际阈值为它与原通用 `block` 构造上限 `2^30` 的较小值；
未提高全局预算。R6d 不是观测 nnz，可能保守地较早选择等价作用；它也不包含输入、最终对象、
JFNK 历史或原生分配器临时量，不能冒充总内存或峰值保证。
`CompiledPayload` 是普通数值矩阵 `whos` 载荷之和，可重复计入 COW 别名，并非进程测量。

`setLinearTerm` 每次初始化清除已有 F；`compileUnitFieldData` 只编译数值，
`makeUnitFieldAction` 在文件局部函数中创建只捕获该值的闭包。其内不保留 State、Scheme、装配器或源回调。
记录继续只保存原模型、状态与 ODE 历史，恢复时重新编译；资源策略不进入检查点科学身份。
BE/BDF/DIRK 仍把作用放在候选隐式残差，FE/显式 RK 仍在原 tableau 的显式阶段求值。
IMEX 的 F 属于显式分区，因此超预算分支明确拒绝 IMEX/split；没有改变它们原有小问题支持范围。

`TestRadiationBlockActionContracts` 检查跨资源策略的冷检查点恢复、粗细粗重编译和 IMEX/split 拒绝路径；
unit-field 回归覆盖 P0/P1/P2、协调/欠分辨角规则、完整斜面 bias、复数、真实源/流入轨迹与系数回调次数。
表示等价、完整研究误差与性能收益分别验证，不能互相替代。

`addSource` 在当前时间调用 `macroFit/microFit`，再乘吸收列对应的行缩放权。`addBc` 以 `macroTraceEvaluate/microTraceEvaluate` 构造流入数据：宏项使用伴随通量，微项使用逐速度流入方向。周期时不添加这些边界载荷。非周期迹也包含当前内部流出分量，因此 `S` 不能普遍当成只依赖时间的外力。

这里两个 trace 方法的返回值保留 `physical-points × fields`；传给 `AdjointAssembly` 的物理函数回调必须显式用非共轭转置 `.'` 转成 `fields × physical-points`。这与 `Space.feval` 的公共约定一致，不能按是否方阵猜测布局。每面点数恰等于宏/微模式数时也必须成立；新回归分别用 P1 的微观 4×4 和 P2 的宏观 3×3 迹验证空间常量与匹配入流消去，保持真实 assembled/action 两条路径。

`setSourceTerm/computeS` 在每次 RK 阶段或 Newton 残差评估时，临时把传入候选向量拆为 R2 的 `U/G`，
边界迹据此计算；函数返回或回调抛错后恢复原 `Dofs/Coefs/Cache/Status`。
派生 `F`、接受步历史和时钟不在残差调用中重建或提交，不为每个候选复制整个 State。
把内部流出冻结在上一个接受状态会使普通 SSPRK2/SDIRK3 失去其标称阶数，并不是这里另行定义的分裂方法。

无边界回调、只有规定的 `(x,v,t)` 体源时，源投影只依赖固定空间和当前阶段时间；
该分支显式使用公共 ODE 合同 `struct('timeFunction',...)`。当 L 为数值矩阵且没有 F 作用时，仍可保留直接线性阶段；
采用非空 F 的大算子分支仍走 JFNK，声明的时间源只在该阶段残差内绑定一次，候选相关边界仍逐次求值。
源投影的 `Coefs.SU/SG` 计算是临时工作，不把未接受的候选源缓存写入状态。
线性稳定性实验必须对完整残差 $M^{-1}(LW+S(W,t))$ 取线性算子，而不能只检查 $M^{-1}L$。
`step` 根据表示向公共积分器传 `M/L/S` 或 `M/F/S`；二者表达同一个 R5。解包后依次执行可选滤波、可选正性限制和物理重构。

`TestRadiationStageContracts` 用实际二维 P0、两单元、宏 3/微 4 的小系统，
从完整残差独立构造仿射算子，比较 FE/SSPRK2/SDIRK3 的一步 tableau 及完整时段的矩阵指数参考，
并分别核验齐次边界、线性时变流入的标称时间阶；这不替代所有离散空间上的稳定性证明。
另检查候选源成功/异常后的接受工作空间恢复，以及周期纯体源的显式 time-only 计算与解析积分。

## 空间算子与显式时间稳定性

周期条件下 $D_{21}=-D_{12}^*$ 的交替伴随结构可以产生实部非正、虚部很大的输运特征值。
对空间生成元的特征值 $\lambda$，Forward Euler 要求 $|1+\Delta t\lambda|\le1$；
仅检查 $\Re\lambda\le0$，或较小物理域上的一组谱值，不能据此认证原网格和终点时间。
完整非周期生成元还包含 R5 的候选状态边界项。

实际四单元周期 P0、宏 3/微 16、$h=1/64$、$\varepsilon=\sigma_s=1$ 的原生算子包含
$\lambda\simeq-16.4407882211\pm140.666614978i$。
对原候选 $\Delta t=0.5/129$，$|1+\Delta t\lambda|\simeq1.083456>1$，
所以即使该模态的空间实部为负，长期 FE 演化仍会放大它。
完整微投影修正的是 R3a 的宏矩泄漏；它不消除这个独立的 FE 稳定域问题。

`isotropicInflowExample` 的 P0 分支使用 SSPRK3，保留其物理时间步和扫描参数。
线性稳定多项式为

$$
R_3(z)=1+z+\tfrac12z^2+\tfrac16z^3. \tag{R3b}
$$

`TestRadiationTimeMethodContracts` 用上述实际小空间的完整生成元、独立 R3b 一步作用、
物理角样值能量及正常示例入口检查这一选择；完整默认调用的物理结果另行解释，不能从小系统推出保正。
这些小空间结果不构成一般网格、边界、欠分辨速度表示、缩放参数或非正规算子的统一稳定性与保正证明。
状态有限、时间循环结束也不能替代质量、物理密度、尺度和独立参考的数值检查。

### 原生分布正性的范围

SSPRK3 的 SSP 性质以底层 Forward-Euler 更新已经保持目标正锥为前提。
谱稳定或时间步足够小，不能代替这一前提。当前交替宏通量与微投影闭合包含有符号的角耦合；
不能把独立逐速度有限体积的非负系数证明直接移给它。仅看到 $I-\Pi$ 的负系数也不足以证明完整算子失去正性，
因为宏贡献可能抵消；必须检查同一物理分布坐标下的完整作用。

正性应在同一物理分布坐标下检查。设 $Q$ 将原生角样值提升到相容宏矩/微残差，
$R$ 是物理重构，完整 packed 仿射方程为 $\dot W=A_WW+b_W$。保持正锥的必要条件是

$$
\dot f(0)=R\big(A_WQf(0)+b_W\big),\qquad
f(0)\ge0,\ f_i(0)=0\ \Longrightarrow\ \dot f_i(0)\ge0. \tag{RP1}
$$

检查必须包含真实候选边界项，并验证提升、重构与完整生成元的轴和物理含义。
当前 hybrid 离散格式没有一般的原生 $f_j\ge0$ 保持保证；不能把减小时间步、
空间谱位于左半平面或 SSPRK3 名称当作对所有非负初值的保正证明。

已有 `applyPositivityLimiter` 只处理第一宏密度矩 $U_1$ 的空间系数；
$\rho\ge0$ 不能推出每个角速度的 $f_j\ge0$。
即使密度处处为正，也可能出现负角样值；仅由密度触发的限制器不会修复这类情况。
不以开启密度限制器、逐角截断 $f$ 或回写历史的方式把当前结果标记为分布正性通过。

若引入保正 kinetic 通量，必须给出明确 CFL/碰撞非负系数条件，在共享面上保持通量守恒，
并同步验证宏微投影、质量通量抵消、微宏矩约束及相应扩散极限。
这种不同格式不能从现有密度限制器或矩一致性直接继承分布保正结论。

| 公式/组件 | 代码入口 |
| --- | --- |
| R1、参数及边界类别 | `RadiationScheme.setup/configure`、`MmDgScheme.setup` |
| R2、拟合、重构 | `MacroMicroState.setLevels/setDecomposition/setScaling`、`macroImpl/microImpl/macroCoefficients/distribution/kineticReconstruct` |
| 权重隔离的空间细化 | `MacroMicroState.refine/copy` |
| PDE 角表示支持域 | `MmDgScheme.initialize` 的前置验证 |
| R2a、物理密度泛函 | `MacroMicroState.density` |
| R3、R3c 闭合选择与编译诊断 | `MmDgScheme.setFreeTransport` |
| R3a、完整微上风投影 | `MmDgScheme.addFreeTransport/addBc`、`UpwindAssembly` |
| R3b、P0 显式时间选择 | `isotropicInflowExample`、`TestRadiationTimeMethodContracts` |
| R4 | `MmDgScheme.setScaling` |
| R5 | `MmDgScheme.setMassTerm/setLinearTerm/step` |
| R6、R6c | `MmDgScheme.addCollision`、`applyUnitFieldData` |
| R6a–R6b | 文件局部 `compileUnitFieldData/makeUnitFieldAction/applyUnitFieldData` |
| R6d、表示和载荷 | 文件局部 `linearStorageEstimate/unitFieldPayload`、`Pattern.linearStorage` |
| 体源、流入 | `MmDgScheme.addSource/addBc`、`MacroMicroState.*TraceEvaluate` |
| 诊断 | `MacroMicroState.density/updateHistory` |

`History.mass` 使用空间物理积分及 `density`。`History.freeEnergy` 当前记录未缩放 $U,G$ 的空间系数平方和的一半；在缩放或非正交微基下，它不是通用的物理 $\int f^2/(2E)\,dx\,dv$，不能据此断言物理熵耗散。限制器对负单元平均值进行截断时会改变质量；滤波与限制器均不提供普适的守恒/正性保证。

持久化的 `History.mass` 等诊断按保存值读取。比较数值历史时必须同时检查诊断定义、
测度和模型身份；需要另一种诊断定义时显式重算，不能仅更换列名。

`TestSolverContracts` 覆盖状态复制不共享可变权重、纯微缩放重构、拟合/重构互逆和密度不依赖过期重构缓存。下面的应用验证补充了指定两速度尺度下的扩散极限参考；缩放代数及这一组有限参数试验均不构成所有速度表示、边界和参数下的 AP 定理。

## 纯计算入口与验证范围

`mdemat.application.radiation.problem(xSpace,vSpace,initial,tFinal,dt,config=...)`
返回显式问题记录；`vSpace` 为宏/微 `custom.kinetic.WeightedSumSpace`，可使用纯宏、纯微或组合表示。
`initial(X,V,t)` 对成对的物理位置与速度返回 `1 × N` 样本，有限标量表示各向同性常数。
初值、源项及流入回调中的 `V` 都是 `VLhsNodes/VRhsNodes` 转换后的物理 Cartesian 速度。
`state.distribution(xRef,v)` 与 `state.kineticReconstruct(v=...)` 则直接评估速度基，
`v` 必须使用该基的 chart 坐标，可直接取对应表示的 `Projection.Nodes`：圆的 chart 是角度
`theta`；默认球面 `cossph` chart 是 `[-cos(vartheta);phi]`，不是三行 Cartesian 向量。
一维 symmetry 区间及两离散速度的 chart 与物理速度分量相同。
纯问题入口接受独立的全局角表示或 `custom.kinetic.AngularSampleSpace` 原生角节点表示；
实际域须为 Sphere，或声明 symmetry reduction 的有限一维区间。无界 Hermite 速度域不属于该模型。
宏侧还要求原有 product-form 基；混合表示共享物理域与 chart 维数。
二维 symmetry 的宏 `common.spm.angularSpace(2,...)` 与微
`custom.kinetic.angularSamples(3,...)` 实际同属三维球面，
因此按实际几何兼容，而不按 factory 输入维数或 reduction 标签机械拒绝。
`problem` 建立问题描述；真正求解前，`MmDgScheme.initialize` 在 reset、缩放、拟合或装配之前检查当前核的支持域：

- 宏 Gram 必须在舍入预算内为单位矩阵；宏基在宏/微采样点的值必须实值。
- 微侧必须是原生节点表示：`Type='nodal'`、`NPoints=NDofs`，且原生基值/Design 在舍入预算内为单位矩阵。

单位矩阵的无穷范数误差预算为 `256*eps(class(matrix))*max(1,numberOfModes)`；这是原生坐标一致性的检查，
不是时间稳定性或连续角精度容差。仅有 nodal 类型或相等数组尺寸不足够；自定义 RBF epsilon 也可能产生非基数的原生 Design。
非正交宏基、modal 微表示或非基数微表示会得到明确的 `UnsupportedMacroMetric`、
`UnsupportedMicroRepresentation` 错误。非零虚部的角基样值得到 `UnsupportedComplexAngularBasis`；
零虚部复数存储不会因此被拒绝，实角基下的复数解系数也不因该检查被拒绝。
当前输运/奇偶罚项使用实角基与正交宏矩的推导，不支持一般度量或复角基 PDE。

这些限制属于求解核。通用 `MacroMicroState` 的一般可逆 Gram 重构、缩放、复制、细化及数据记录读取仍保留，
不会因为状态能重构就宣称当前 PDE 已支持它。
例如 `common.spm.angularSpace(1,2,reduction='topology')` 的两点 $S^0$ Gram 为 $\operatorname{diag}(1,3)$，
可用于数据拟合/重构与记录往返，但当前 MmDg 会明确拒绝其非单位宏度量。
`TestRadiationMomentBoundary` 使用该真实工厂、普通积分下非对角 Chebyshev Gram、复数编码矩阵、零/带符号/复数权、
记录往返和细化隔离检查 R2，并包含受支持表示与不受支持 PDE 表示的正负对照。

`solve(problem,observe=...,callback=...)` 创建独立的状态和可变缩放权，复用上述全部数值组件。
默认不构造计时器、可视化器、分析器，不需要精确解、参考文件或输出目录。
显式 observer 的 `F` 分量对应选定角 chart 节点的物理样值，在空间方向仍存有限元系数；
`U/G` 是对应宏/微系数或矩序列。`run/converge` 的观察适配器把物理回调转换成这些对应量，
统一向通用采样观察器提供 `fields × physical-points`，不把 raw RBF 系数当分布样值。
`custom.execution.compute` 依次调用 `initialize`、`preStep/step/postStep`；
报告和输出由显式 `run/converge` 或调用者回调承担。
问题记录的顶层字段为封闭 schema：未知、缺失字段或版本/模型不匹配均拒绝。
`config` 内部允许开放扩展元数据；它不是顶层拼写错误的容错入口。

一个满足上述支持域的静默计算入口是：

```matlab
mesh = mdemat.data.mesh.Grid.uniform([0,1],2);
xSpace = mdemat.common.fem.Space(mesh, ...
    mdemat.common.fem.orthotopeExpansion(1,1));
macro = mdemat.common.spm.angularSpace(1,2,reduction='symmetry',np=8);
micro = mdemat.custom.kinetic.angularSamples(1,4,reduction='symmetry');
vSpace = mdemat.custom.kinetic.WeightedSumSpace(macro,micro);
problem = mdemat.application.radiation.problem(xSpace,vSpace,1,.002,.001, ...
    config=struct('scattering',1));
result = mdemat.application.radiation.solve(problem);
f = result.state.distribution(0,micro.Projection.Nodes);
rho = result.state.density(0);
```

这里初值为均匀平衡；`f` 是物理分布样值，`rho` 是物理角积分，不能从 `Dofs.U` 直接当作分布系数读取。
`runtime=struct('Level',1)` 可显式请求运行报告；具体字段见 [运行观察合同](observation-and-mesh.md)。
一般数据重构则直接构造 State、调用 `macroFit/microFit` 和 `distribution`，不必经过受限的 MmDg 求解核。

| 验证及独立参考 | 代码入口和预声明界 |
| --- | --- |
| 均匀 $f=1$，纯宏/纯微/组合及圆、球角表示 | `TestApplicationRadiation.uniformEquilibriumUsesEveryVelocityRepresentation`；重构与物理质量误差界分别为 `2e-10`、`3e-10` |
| 均匀散射、吸收、常体源 | `homogeneousScatteringAbsorptionAndSourceMatchExactSolution`；直接比较下式，误差界 `8e-7` |
| 两速度扩散尺度、固定空间网格与时间步 | `diffusionScalingHasAnIndependentTelegraphReference`；$\varepsilon=0.1,0.01$，$\Delta t=0.005$，密度与 R7 误差界 `3e-3` |
| 纯微周期自由输运及时间依赖流入 | `pureMicroFreeStreamingAndTimeDependentInflow`；连续参考 $1+0.1\cos(x-vt)$、$1+0.2(x-vt)$，P1 空间界 `2e-3`，可精确表示的线性流入界 `2e-10` |
| 真正二维、三维空间的均匀平衡 | `uniformEquilibriumInTwoAndThreeSpatialDimensions`；每轴两个单元、Q1 空间、圆/S2 组合角表示，重构与质量界 `3e-9` |
| 滤波及密度限制 | `angularFiltersDampHigherModesAndPreserveMass`、`densityLimiterUsesPhysicalSamplesAndPreservesAdmissibleMeans`；检查显式模态衰减、物理质量及体积节点密度 |

均匀两速度参考为
$f_\pm(t)=q/\sigma_a+(1-q/\sigma_a)e^{-\sigma_at}
\pm0.2e^{-(\sigma_s+\sigma_a)t}$，测试使用 $\sigma_s=0.7,\sigma_a=0.2,q=0.3$。

对 $v=\pm1$、$E=1/2$、$\sigma_s=1$、$\sigma_a=q=0$，令
$r=(f_++f_-)/2$、$j=(f_+-f_-)/2$，则

$$
\begin{aligned}
r_t+j_x/\varepsilon&=0, &j_t+r_x/\varepsilon&=-j/\varepsilon^2,\\
\lambda&=-\frac{2k^2}{1+\sqrt{1-4\varepsilon^2k^2}}, &r&=1+a e^{\lambda t}\cos(kx),\\
j&=-\varepsilon\lambda a e^{\lambda t}\sin(kx)/k, &f_\pm&=r\pm j.
\end{aligned} \tag{R7}
$$

该实慢模态参考要求 $2\varepsilon k\le1$；测试取 $k=1,a=0.1,t_f=0.05$。
物理密度为 $\rho=2r$，热极限为 $2(1+a e^{-k^2t}\cos(kx))$。
这是指定离散速度、周期边界、尺度和误差界下的验证，不替代连续角空间、一般非均匀散射或其它边界的极限研究。

限制器只针对第一宏密度模态在体积积分节点的实值。节点系数顺序与积分节点顺序可以不同，代码先用 $B^TC$ 评估，再用设计矩阵逆映射。
`MmDgScheme.applyPositivityLimiter` 的 Zhang–Shu 分支在 $\bar u_K\ge0$、$u_{\min,K}<0$ 时采用
$\theta_K=\min(1,\bar u_K/(\bar u_K-u_{\min,K}))$，令
$u_K^{\rm new}=\bar u_K+\theta_K(u_K-\bar u_K)$；只缩放空间涨落，保留平均值并限制这些采样点。
已有 `densityLimiterUsesPhysicalSamplesAndPreservesAdmissibleMeans` 验证的是这个可容许平均值域。

若平均值本身为负，当前 fallback 把该单元整个第一宏密度多项式置零。
在 Gaussian 预设的实密度、单位宏常数角积分及无分解缩放下，其一次调用的物理质量变化为

$$
\Delta M_{\rm fallback}
=\sum_K |K|\max(-\bar u_K,0)\ \ge0.
$$

移除负单元质量会**增加**总质量；该 fallback 已明确属于非守恒分支。
这与非负平均值域内的均值保持是不同合同，不能把后者外推给负平均值。
它仍不保证整个单元或完整相空间分布非负，负 $f$ 样本也不能单独判定密度限制器失效。
`cutoff` 的模态分支只截断平均系数，节点分支截断采样值，均不能宣称普适的守恒限制器。

标准空间 modal 工厂使用常数首模态与零均值高阶模态，
其首系数具有这里所用的单元平均值身份。自行缩放、混合或替换空间 modal 基底后，
首系数未必仍等于物理平均值；这类自定义非标准基底开启 `positivityLimiter` 的均值、保正及守恒行为
不在标准工厂限制器合同的保证范围内，必须独立验证。
这不改变数据层的一般基表示能力，也不意味着当前接口已经为该扩展增加了拒绝或修复逻辑。

`rot` 滤波每接受一步使用 $\sigma_k=[1+(s_N^{-1}-1)\eta_k^4]^{-1}$；固定强度下改变步数会改变总衰减。
`exp` 使用 $\sigma_k=\exp(\log(s_N)\Delta t\eta_k^p)$，强度按单位时间解释。
这里的滤波验证不作为时间精度或物理熵耗散的证明。


## 可控的圆周近似研究

源码测试 fixture `tests/helpers/methodDemos/angular/angularApproximationStudy.m` 保留四个目标函数、原 modal/nodal/hybrid 扫描和固定 profile 参数；同目录 `angularRepresentationStudy.m` 保留七个输运角剖面、五组表示和全部原 DOF 预算。两者都是纯角向研究，`MeshType="notApplicable"`，不宣称空间 PDE 网格能力。`Details` 返回 chart、目标样本、重构值和误差，`Tables` 总是提供具名误差表。

```matlab
% Source-checkout verification fixture; not an installed application.
root = mdemat.utils.environment.projectRoot();
addpath(fullfile(root,'tests','helpers','methodDemos','angular'));
help angularApproximationStudy
help angularRepresentationStudy
```

这两个开发 fixture 保留自己的测试专用控制记录：前者有参考点数、模态／节点数和混合配置，后者有 DOF 预算。具体调用以各自帮助和测试为准；它们不使用或定义应用层的配置 API，也不依赖已删除的生产配置桥。默认不绘图、不写文件；显式非空 `outputDirectory` 保存结果和误差表，`overwrite=true` 才允许覆盖，`plot=true` 单独启用图形。

拟合与评估都使用角 chart。宏投影满足
$M c=\overline B W f$，节点残差通过原 design solve 求系数；不把 RBF 系数当成节点值，
原角节点顺序与 `pi/6` 偏移保持不变。连续近似研究显式选择 Gaussian 核
$\psi_j(\theta)=\exp[-(\epsilon(\theta-\theta_j))^2]$，
$h=2\pi/n$、$\epsilon=1/h$。这里使用现有 RBF 的 Euclidean chart 差，
不是绕圆最短距离，也不是周期核；chart 接缝处不保证连续或旋转不变。
`result.Details.representation` 及表格 manifest 保存 kernel、chart、距离定义与每组实际形状参数；
纯宏组的 nodal 参数用 `NodalDefined=false`、`NaN` 明示不适用。
这些研究的误差是均匀 reference 网格上对这个明确连续扩张的采样误差，
不是离散速度原点插值的精度，也不承诺连续质量守恒。不同采样网格使用同一个目标函数。
`angularRepresentationStudy` 的窄束采用圆周截断 Gaussian 的解析归一化：

$$
g_\sigma(\theta)=
\frac{\exp[-\operatorname{wrap}(\theta-\theta_0)^2/(2\sigma^2)]}
{\sigma\sqrt{2\pi}\,\operatorname{erf}[\pi/(\sqrt2\sigma)]},
\qquad\operatorname{wrap}(\alpha)\in[-\pi,\pi),\quad\theta_0=\pi/6. \tag{R8}
$$

归一化不随 reference/modal/nodal 的采样点数改变。原有
$\sigma=0.20,0.10,0.05$ 均保留；粗角积分仍可能欠分辨窄束，不能把离散归一化冒充连续质量正确。
`TestAngularStudies` 调用这两个实际入口：独立 Fourier 多项式投影及原节点插值界为
`2e-12`；`angularRepresentationStudy` 平滑输运剖面 DOF `9 -> 17` 要求相对 $L^2$ 误差低于 `2e-3` 且改善至少
20 倍，其连续平均值独立取
$1+\cos(\pi x_0)\cos(\pi y_0)J_0(\pi\sqrt2)$。

## 离散角点与连续重构的边界

PDE 默认 `custom.kinetic.angularSamples` 采用窄 Gaussian 原点扩张（形状参数为原点间距倒数的 $10^5$ 倍），
在原点拟合可精确，但非原点值可能为零；这是现有基函数的真实值，不能据此认证连续角分布。
调用 `distribution` 于外点本身仍合法，返回的是所声明基函数的扩张值。
`angularApproximationStudy/angularRepresentationStudy` 因为要比较连续角近似，才显式使用上一节的有限 $1/h$ 核宽；不改变 PDE 的默认表示。

Gaussian 研究 `plotAngleDist2d` 在含微部时仅使用该微空间自己的原点，绘制
$e(\theta_j)=\int_{\Omega_x}|f_h(x,\theta_j)-E|^2/(2E)\,dx$ 的标记点，
标注为 native ordinates，不连线推断其间分布。纯宏表示保留连续模态曲线。
源码实际计算 `abs(F-M).^2/(2*M)`，$M=E$；没有对数、负 $f$ 裁零或额外 `real()`。
这是空间积分后的二次距离角点样本，并非对数 Boltzmann 熵；实的负样本及复样本都按模平方计入。
常数 $f_h=E$ 的所有原点样本必须为零。
混合边界迹继续使用所声明 RBF 与现有离散弱式；当前没有任意连续角重构的质量保持保证，
也没有通过给外点填零或未经证明的额外投影来取得这种保证。

### 连续二次耗散与离散合同

对足够正则的连续周期 BGK 纯散射方程
$\partial_t f+v\cdot\nabla_x f=\rho E-f$，设平衡 $E=E(v)>0$ 与空间、时间无关，
$\int E\,dv=1$、$\rho=\int f\,dv$，则

$$
H_E(f)=\int_{\Omega_x}\int\frac{|f-E|^2}{2E}\,dv\,dx,
\qquad
\frac{dH_E}{dt}=-\int_{\Omega_x}\int\frac{|f-\rho E|^2}{E}\,dv\,dx\le0.
$$

证明使用周期输运项抵消、碰撞残差 $f-\rho E$ 的零角平均及加权正交分解；
复数情形取时间内积的实部。它不要求 $f\ge0$，也不要求 $f$ 与比较函数 $E$ 有相同总质量。
质量不同只意味着这不是归一概率的 KL 散度，在给定质量约束下的最小值也不必为零；
不能以质量不匹配或负实样本为由否定这个二次恒等式。

连续恒等式不自动成为当前离散格式的 H 定理。`History.freeEnergy` 使用未加微角 Gram 的系数度量；
负均值 fallback 不守恒，欠分辨组合也未必具有协调角积分。末态二次距离为正、
另一度量下降或若干图样本有限，均不足以证明物理 $H_E$ 的逐步耗散。

## 应用边界的身份与工作空间

空间阶数来自实际 `spatialSpace.Element.Basis` 的分离因子大小（Element 直接拥有 Basis），`xBasisOrder` 是每轴基数，`NLocalDofs` 是总基数；二维 Q2 为每轴 3、局部 9，P2 为每轴 3、局部 6。`solve` 分别返回 `spatialBasis.PerAxisSizes/LocalDofs/Pattern`，拒绝与显式配置冲突的标签，避免把总数当成每轴阶数。

`macroFit/microFit`、函数评估和边界迹各自拥有一次临时工作空间，不在不同函数、时间或节点之间隐式复用缓存。宏投影和微残差的恢复都使用 R2 的相同缩放；微残差样本必须经过其自身表示的插值/投影，才能成为微自由度。`WeightedSumSpace.invRhs` 仅移除已知物理宏分量，不是微系数的逆映射。零缩放不允许逆系数恢复。

辐射数值研究统一使用具名 options；相邻 JSON 默认数据、个人 `configFile` 和显式选项按顺序解析。`gaussianRadiationExample` 通过 `reference/numeric/orders/velocityPairs/velocityPreset` 等公开字段控制扫描，可用 `reference=false` 与一组合法速度对做短的正常路径验收。`velocityPreset="varyNv"` 和 `"varyNu"` 保留两套完整原参数，显式 velocityPairs 优先；独立 `reference*` 参数控制真正的参考离散。Gaussian／beam 的非空 `source`、`absorption` 改变物理模型，必须设 `reference=false`，不能沿用原参考宣称精度。原完整参考与扫描规模仍为默认。空 outputDirectory 禁止检查点和导出；plot=false 保留计算。四个空间 PDE 入口真正切换 structured/unstructured，返回全部扫描的 `Details.Cases`；缓存包含实际网格家族、种子和终点时间身份。密度图绘制完整物理单元；物理切片取有限元迹，在公共面上按显示约定取平均，数值通量不使用此显示约定。

`angularRepresentationStudy` 的角向离散总变差定义在圆上：$\sum_j|u_{j+1}-u_j|$，并令最后一个邻居为第一个样本。该诊断包含周期闭合边，对循环移动样本不变，且与解误差分开报告。

## 宏微投影的局部工作区

`MacroMicroState` 的 `macroFit/microFit`、`macroFEval/microFEval`、
`macroTraceEvaluate/microTraceEvaluate` 和 `kineticFEval` 各自在实际动态类型的
独立 scratch 上计算。复制保留派生类的数学参数、迹计算需要的已接受系数和
底层只读空间；求和空间的权重单独拥有，临时采样缓存不继承。这里不改变
宏微分解、矩及微观残差的定义，也不把采样缓存变成接受态。

成功和失败均不改写原状态的 `Cache/Status`。`onCleanup` 管理本次投影的运行
标志；回调不能重入同一原状态的投影、lazy 入口、reset 或缩放，也不能替换
`Levels/Decomposition/Cache/Status`。这些公开数值字段在空闲状态仍可正常设置。
实际类的 `macroImpl/microImpl` 阶段照常分派，派生方法可修改真实数学阶段。
`TestMacroMicroProjectionOwnership` 检查派生阶段、失败清理、缓存隔离和回调重入。

固定历史记录 `state-macro-micro.mat` 中的微观模态空间有三个系数，但只在
$S^0=\{-1,1\}$ 的两个节点采样，故其 Gram 矩阵秩为二。记录导入保留这些
原始数据，不等于认证该采样规则能唯一确定三个系数。直接 staged 路径和局部
投影路径均明确拒绝这一欠定拟合，不采用伪逆或放宽秩阈值。正例独立使用三个
模态、四个 Gauss 节点，验证可辨识投影及派生阶段；该历史记录继续作为失败不
泄露工作缓存的负例。


## 空间表示与边界采样

原显式 tensor expansion 使用其自有参考求积，native simplex recipe 使用 FEM 的正参考规则；体积分始终乘以实际仿射 Jacobian。边界的流入／流出判断逐物理点使用该点所属单元的真实外法向，而不是假设同一参考面编号共享一个 Grid 法向。native assembly 的单面回调按实际坐标定位并恢复参考点。角向重构与标量空间基线性组合可交换，所以 `kineticReconstruct` 直接组合空间系数，避免采样后再投影回同一个空间；输出仍为 spatial-DOFs-by-angular-points，接受态与 checkpoint 行布局不变。该恒等式不将 RBF 系数冒充角节点样本。
