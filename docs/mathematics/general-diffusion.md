# 容量、变系数与反应扩散

完整求解器求解

\[
\rho(x)\partial_tu-\nabla\cdot(K(x)\nabla u)+c(x)u=s(x,t),\quad
u|_{\Gamma_D}=g_D,\quad n\cdot K\nabla u|_{\Gamma_N}=g_N,\quad
n\cdot K\nabla u+\alpha u|_{\Gamma_R}=g_R. \tag{GD1}
\]

当前固定空间系数 \(\rho>0\)、对称部分正定的实张量 \(K\)、\(c,\alpha\ge0\)，支持 1–3D 仿射 Grid 与单纯形 Triangulation、单一标量基的多个独立字段。系数回调在实际求积点验证；不能将这些采样当作全域椭圆性的证明。曲边、hp、时变容量/刚度、非线性 \(K(u)\) 与瞬态漂移另行设计；非线性势函数扩散见 [DoC-LDG](doubly-conservative-diffusion.md)。

`reactionDiffusionProblem(K,initial,...)` 是新的封闭问题记录，静态数据回调为 `data(X)`，时变源/边界为 `data(t,X)`。`initial` 是物理函数或 `1×nFields` 常数；直接 owner 的 `solve` 接收 `ng×nFields` 系数。旧 `diffusionProblem` 的固定记录语法和原 LDG/SL 族保持不变。

## 物理离散与真实阶段

H1 的 `HeatSolver.createMassForm/createStiffnessForm/createRobinForm` 分别装配容量质量、扩散加反应、Robin 边界质量。LDG 的 `LdgReactionDiffusionSolver.createAssembly` 借用 `custom.dg.LdgEllipticAssembly`，先恢复不加权弱梯度，再施加物理张量质量；绝不把 \(\nabla(Ku)\) 当作 \(K\nabla u\)。两者都产生

\[
M_\rho\dot U=-AU+\ell(t),\qquad
\ell_i=(s,\overline\phi_i)+(g_N,\overline\phi_i)_{\Gamma_N}
+(g_R,\overline\phi_i)_{\Gamma_R}+\text{Dirichlet lift}. \tag{GD2}
\]

连续元采用固定约束 \(U=Pz+g(t)\)，严格保留

\[
P^*M_\rho P\dot z=-P^*APz+P^*\{\ell-Ag-M_\rho\dot g\}. \tag{GD3}
\]

因此 H1 时变强边界必须明确提供 `dirichletTimeDerivative(t,X)`；LDG 弱边界只需边界值。N/R 的时变载荷独立叠加到体源，不能让 `sourceTime` 覆盖自然载荷或将静态载荷加两次。Robin 系数及 facet 分区固定于空间 owner；仅其右端随时间变化。

LDG 梯度和通量恢复的 `solution.Gradient`、`solution.Flux` 均为 `ng×d×nFields`，这里 **Flux=K grad(u)**；物理向外 Fick 输运通量为它的负值。`createMassForm`、`assembleLoad`、`recoverFlux`、`createTimeSource` 是真实可覆写阶段，额外空间参数必须进入 `spatialParameters` 的缓存身份。

## 时间、平衡与资源

实际 `common.ode.OdeIntegrator` 持有时间和接受态；默认 Backward Euler，也可传入具体普通 ODE 方法对象。应用不另建时间循环。提前停止、历史、回调失败均保留实际接受时刻；最终梯度按最终接受时刻的边界数据恢复。一次 prepared 生命周期复用物理稀疏质量/刚度，多字段直接作为矩阵列推进，不构造字段 Kronecker 大矩阵。时变载荷闭包仅捕获装配及数学数据，不形成 owner→integrator→callback→owner 的引用循环。

用 `C1=Space.fit(1)` 表示真实常函数系数（模态基下不能用裸 `ones` 代替），容量质量和能量为

\[
\mathcal M=C_1^*M_\rho U,\qquad E=\tfrac12U^*M_\rho U,
\qquad \dot E=-\operatorname{Re}(U^*AU)+\operatorname{Re}(U^*\ell). \tag{GD4}
\]

无源、齐次自然/周期、无反应时质量守恒；源、反应、Dirichlet 或非零边界通量均可改变质量。非负反应/Robin 和对称部分正定扩散下，齐次问题耗散能量。后向 Euler 对应离散能量不增，不能称为能量守恒。LDG 的 `Report.InitialMass/FinalMass/Energy` 与 H1 的 `Report.Energy` 是物理量，不是裸系数范数；H1 质量可直接用同一物理质量矩阵及 `C1` 求得。

为 `toolbox/examples/parabolic` 添加路径后，调用 [affineDiffusionExample](../../toolbox/examples/parabolic/affineDiffusionExample.m) 可选择 H1/LDG、两类网格、实际时间方法及步长，返回物理误差 `Tables.Accuracy`；显式指定 `outputDirectory` 才保存 CSV、精确 MAT 记录及 manifest。`plot=true` 使每个方法独占 Figure，并叠加实际网格。该二维仿射制造解是单次正确性展示；空间、时间或联合阶数研究使用 [diffusionStudy](../../toolbox/examples/parabolic/diffusionStudy.m)，参见[实验说明](../examples.md)。测试覆盖变系数 \(K(x)\)、容量/反应衰减、各维网格、时变 D/N/R、多个字段、质量/能量、提前停止、重复缓存与失败后复用。
