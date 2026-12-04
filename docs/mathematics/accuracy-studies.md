# 精度研究的数学合同

用户入口分别为 [ellipticStudy](../../toolbox/examples/elliptic/ellipticStudy.m)、[diffusionStudy](../../toolbox/examples/parabolic/diffusionStudy.m) 和 [manufacturedBurgersStudy](../../toolbox/examples/hyperbolic/manufacturedBurgersStudy.m)。它们固定各自问题，共享包内实现 `mdematstudy.pdeStudy`。通用调度与汇总：[accuracyStudy](../../toolbox/+mdemat/+common/+execution/accuracyStudy.m)。单次制造问题位于 `examples/+mdematstudy`，完整求解仍调用 application 的真实算法对象。

## 误差与尺度

在同一物理采样点、正物理求积权重 $w_q$ 上，令 $e_q=u_h(x_q,T)-u_{ref}(x_q,T)$：

$$
E_1=\sum_q w_q|e_q|,\qquad
E_2=\left(\sum_qw_q|e_q|^2\right)^{1/2},\qquad
E_\infty=\max_q|e_q|.
$$

权重包含物理测度，不使用系数欧氏范数。最后一项是采样最大值，不宣称严格函数上确界。研究的 $h=1/n$ 是单位盒每方向名义网格尺度，对扰动非结构网格不冒充最大单元直径。

任意相邻尺度 $s_i>s_{i+1}>0$ 的观测阶为

$$p_i=\frac{\log E_i-\log E_{i+1}}{\log s_i-\log s_{i+1}}.$$

实现复用 `convergenceRates` 的稳定对数比，不假定细化比总为 2。零误差对应阶未定义，负阶保留。只有实际进入渐近区间、其它误差受控时，观测阶才可用于解释方法精度。

## 分离空间和时间

**空间研究**固定时间方法和计划步长、细化 $h$，与连续精确解比较。每层另算同空间的 $\Delta t/2$，记录两个时间离散解的物理差异。控制差异须在三个范数分别不超过主误差的指定比例，才标记该行 `IsolationPassed`。这是一项经验污染检查，不能证明任意非渐近序列的时间误差严格上界。

**时间研究**固定实际空间与初值投影，仅细化 $\Delta t$。以同空间细步 SDIRK3 的解作参考，另将参考步长减半一次核对参考变化。主误差采用较细参考，控制误差采用两份参考之差。空间误差在同一半离散问题的比较中不被误当作时间误差；但参考仍是经过独立细化检查的数值参考，不称作精确半离散解。

默认参考步长为最细主步长的 1/8，另有一份 1/4 步长的检查解；两次参考只在固定空间上准备一次，后续各时间层复用其普通采样数组。结果仅保留轻量记录，不把全部空间、求解器和系统矩阵存进研究表。

**联合研究**明确路径 $\Delta t_i=\Delta t_0(h_i/h_0)^\alpha$，按 $h$ 计算路径阶。如果空间阶为 $p$、时间阶为 $q$，在相应光滑性与稳定性假设下预期主导量级通常为 $h^{\min(p,\alpha q)}$；这不是两个独立阶的测定。此时 `ScientificStatus=JOINT_PATH_MEASURED`，隔离检查不适用。

## 非平凡制造问题

三个一般PDE研究共用

$$u(x,t)=e^{-t}\left(1+0.2\prod_{j=1}^d\sin(2\pi x_j)\right),\qquad d=1,2,3.$$

`manufacturedField` 同时提供解析梯度。椭圆取 $t=0$，$K_{jj}=j/10$、$b_j=j/10$、$c=0.7$，源为 $-\nabla\cdot(K\nabla u)+b\cdot\nabla u+cu$。

扩散取 $\rho=1.5$、同一 $K$ 与 $c$：

$$s=(c-\rho)u+(2\pi)^2\left(\sum_jK_{jj}\right)(u-e^{-t}).$$

Dirichlet 用 $u$，其时间导数严格为 $-u$；Neumann 用 $n\cdot K\nabla u$，Robin 用该通量加 $u$。周期、D/N/R 和混合边界分别绑定实际面编号；混合例子在二维以上同时覆盖三类，反应项使纯自然边界保持有界零阶约束。应用H1入口必须把 Neumann 面编号传到 HeatSolver，不能只传通量回调。

双曲研究为真正非线性制造源问题，$v_j=j/d$：

$$u_t+\nabla\cdot(vu^2/2)=s,\qquad s=-u+u\,v\cdot\nabla u.$$

体源使用解析场，不依赖数值 trial 来强行消除误差。周期与外部状态边界分别具有明确物理含义。完整方程、各case输入与方法选择见源码帮助。

## 隐式阶段内外层精度

研究保留普通ODE方法原有的冻结行尺度和外层验收 $\|R/s\|_2\le\varepsilon$。Newton–Krylov 内层目标为

$$\|J\delta+R\|_{s,2}\le\max(\eta\|R\|_{s,2},0.1\varepsilon).$$

绝对内层目标和外层容差具有同一冻结行尺度单位。ODE阶段不存在额外的左预条件映射，因此对应Krylov工作系统使用相同绝对目标；不把这项映射泛化到任意带预条件的Newton问题。外层残差在候选解上重新求值，原容差不变。native GMRES 的相对停止仍可能产生过紧目标警告，真实方向证书及最终外层验收继续独立执行，不屏蔽警告。

## 结果解释

`Report.Status` 描述计算执行；`ScientificStatus` 分别区分 `CONTROLLED`、`UNRESOLVED_CONTAMINATION`、`JOINT_PATH_MEASURED`、`MEASURED`、`TIMING_ONLY` 或数值失败。表格保留全部原始误差、阶、控制差异和实际终点，不因不利结果就减少研究规模或隐藏行。

二次椭圆、仿射扩散单次patch仍保留在独立例子中，用于再现性与边界提升检查；它们不承担渐近阶验证。DoC、kinetic和radiation的专用研究保持原数学范围，不因新通用调度存在就声称已支持全部模式。

制造守恒律研究的 Rusanov 耗散取 $\alpha=|v\cdot n|\operatorname{hypot}(u^-,u^+)$。它不小于 $|v\cdot n|\max(|u^-|,|u^+|)$，等迹时耗散仍为零，面反号散布仍守恒；本正解邻域中它是光滑函数，适合隐式 Jacobian 差分。常用 max 波速在等正迹附近令 $m=(u^-+u^+)/2$、$\delta=u^+-u^-$，耗散含 $\delta|\delta|/4$，只有 C1 正则性。对 $f(\delta)=\delta|\delta|$，central4 在零点的导数近似为 $2h/3$ 而真实导数为零，不能按四阶平滑误差估计解释方向算子。对照保持原网格、步长、基及外层验收不变；标准单次 Burgers 物理例子的 max 波速和显式方法仍保留。这里选择了适合该研究的合法谱半径上界，不声称通用 Newton 能解任意非光滑通量。
