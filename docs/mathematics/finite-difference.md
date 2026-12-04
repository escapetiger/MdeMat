# 有限差分的数学合同

## One-dimensional second derivative

`common.fdm.secondDerivative(n,domain,Boundary=...)` builds the sparse central
approximation to **positive** $\partial_{xx}$ on a uniform one-dimensional mesh:

$$
(Lu)_i=\frac{u_{i-1}-2u_i+u_{i+1}}{h^2}.
$$

For Dirichlet boundaries, $n$ denotes interior points, $h=(b-a)/(n+1)$ and
`boundaryLift` is $B$ in

$$
u_{xx}\approx Lu+B\begin{bmatrix}g_a\\g_b\end{bmatrix}.
$$

Thus $-u_{xx}=f$ is solved by `(-L)\(f+B*[g_a;g_b])`. This sign convention is
covered by an independent quadratic solution with nonzero boundary values.
For periodic boundaries $n\geq3$ denotes distinct points (the endpoint is not
duplicated), $h=(b-a)/n$, and the two corner entries implement wraparound.
`L*ones(n,1)=0`; solving periodic Poisson additionally requires compatible
forcing and an explicit gauge, which this stencil generator does not select.

Taylor expansion gives $Lu=u_{xx}+h^2u_{xxxx}/12+O(h^4)$ for a smooth function.
`tests/unit/TestFiniteDifferences.m` checks the exact quadratic, independent
Dirichlet sine refinement and the periodic Fourier eigenvalue
$-4\sin^2(\pi k/n)/h^2$. Its refinement acceptance targets second-order error.

Construction checks the physical scale before returning a stencil. Both
$1/h^2$ and the actual diagonal magnitude $2/h^2$ must be finite and
positive; an unrepresentable coefficient raises
`mdemat:fdm:UnrepresentableGrid`. Coordinates must increase, interior
Dirichlet nodes stay strictly between the endpoints, and the last periodic
node stays strictly below the upper endpoint. `MaxNodes` bounds allocation
before the coordinate arrays and sparse column pointers are created.

## 非结构节点广义差分

`common.fdm.GeneralizedLaplacianOperator` 使用现有 Triangulation 顶点，不创建新 Grid。
对节点 $x_i$、邻域 $J_i$，取尺度 $h_i>0$ 和总次 $|\alpha|\le p$ 的多项式

$$
P_{j\alpha}=\frac{((x_j-x_i)/h_i)^\alpha}{\alpha!},\qquad
P^T w_i^{(\beta)}=h_i^{-|\beta|}e_\beta.
$$

以距离权重的最小范数解得到实际微分权重；Laplacian 为各方向 $\beta=2e_k$ 的和，
一阶权重用于真实法向导数。移位、尺度化和 thin SVD 认证避免以正规方程求逆掩盖秩缺失。
缺秩时扩邻域，仍不足则具名失败，不暗中降阶。稀疏矩阵、局部 stencil、转置/伴随作用
共享同一份已认证权重；真实派生阶段及其数值参数参与缓存身份。

在形状规则、邻域条件受控的光滑网格族上，二阶微分截断通常为 $O(h^{p-1})$。
p=2 保证二次多项式再现，不能对任意不规则点云声称二阶；p=3 的独立正弦制造解用于
验证近二阶细化。局部多项式精确性不等于全局单调性、对称性、正定性或最大值原理。
时间积分调用现有 ODE，不重复实现推进器；隐式方法也不能自动修复不稳定的空间谱。

周期节点按实际平移关系取商，最小镜像邻点允许同一未知量的多个平移像，
`Plan.Points`、`MeshVertexToNode` 明确独立未知量和原始顶点的关系。
非对称广义差分的周期 Poisson 兼容条件是实际离散左零空间 $\ell^Tf=0$，
不能把普通节点算术平均当成左零空间；解仍须显式 gauge。

`generalizedBoundaryRows` 单独构造 $\alpha u+\beta n\cdot\nabla u=g$。
盒边界用 Axis/Side；一般直边/平面边界用 NodeIds 与单位外法向 Normals。
一致的重复 Dirichlet 角点共用同一方程，冲突的法向导数角点须显式 faceMasks。
边界自由度消元、方程替换和恢复沿用已有 FDM 机制，不混入具体物理模型。

`TestGeneralizedFiniteDifferences` 验证一至三维精确性、稀疏/stencil/伴随一致、Robin、
周期商节点与真实左右零空间、完整 PDE、派生参数/失败恢复及独立制造解细化。
