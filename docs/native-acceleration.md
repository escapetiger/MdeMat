# 可选原生计算核

版本固定为 **1.0.0**。原生核只加速普通数值数组的计算，不持有 State、Space、
回调、方法历史或跨调用缓存。具体算法类及其可覆写阶段保持原接口。

## 构建与使用

在已配置 C 编译器的全新 MATLAB 进程中，从源码仓库运行：

```matlab
mex -setup C
buildtool nativeTest
```

本地验证平台为 Windows MATLAB R2025b 和 MinGW。其它平台的构建不作为已验证结果。
普通使用不需要编译器；安装包若带有匹配的本机二进制，也不需要重新编译。
更新 C 源码后需重新构建，构建产物和对应的 `.mexbuild.json` 都是可再生成文件。
打包时核对 C 源码与二进制的 SHA，拒绝不匹配的产物。

```matlab
V = mdemat.common.fdm.applyStencil(stencil,U);                 % auto
R = mdemat.common.fdm.applyStencil(stencil,U,backend="matlab");
N = mdemat.common.fdm.applyStencil(stencil,U,backend="native");
```

`native` 是显式能力请求，缺失二进制时抛出 `NativeUnavailable`，不支持的存储或
浮点范围抛出 `NativeUnsupported`。`auto` 在上述不支持情况和已识别的加载失败时
使用 MATLAB；非法索引、错误轴形状和实际超预算不会被静默吞掉。
Sparse 输入、single 权重、极端乘积范围，以及需要保留 MATLAB 复数零存储约定的
特殊抵消保留便携路径。可执行示例见 `toolbox/doc/NativeAcceleration.m`。
实测小模板的原生调用开销可能超过计算收益；`auto` 因此按预计非零贡献数乘字段数选择，
少于 4096 个输入值直接走便携路径，预计少于 16384 次贡献也保留 MATLAB 路径。
这些值是本轮基准下的保守分派界线，
不是数学能力边界；显式 `native`/`matlab` 始终可用于独立对照。

## 数学与存储

给定离散关联 $(r_e,c_e,w_e)$，对字段列 $f$，普通作用为

$$V_{r,f}=\sum_{e:r_e=r}w_e U_{c_e,f}.$$

转置作用交换行列关联；伴随同时将 $w_e$ 替换为 $\overline{w_e}$。
重复关联累加，不阈值裁剪小值。边界和 ghost 数据已在传入模板中声明，不引入物理边界策略。

`indexed` 核直接遍历一基 CSR 行偏移、列号和权重。
`uniform` 核按原偏移优先顺序遍历内部行，然后遍历边界 CSR，
不先展开整套 COO 行/列/权重，也不逐字段创建取值与乘积数组。
所有公开可变记录每次验证：版本、行分区、偏移、索引范围、权重、输入轴和容量。
原有 `maxBytes` 的保守数值数组门槛保持；额外原生验证临时区无法容纳时自动回退。
复杂输出归一化的可能工作区也在原生可用性检查内，不以降低精度获得容量。

输出不可避免地占用 $O(n_{out}n_f)$；uniform 分区验证使用 $O(n_{target})$ 字节标记，
完成后释放。C 核没有持久内存，不引入 OpenMP 或 `fast-math`，也不改动全局线程设置。
显式数组模型与操作系统进程峰值是不同指标，不能互相替代。

接口采用 [interleaved complex C API](https://www.mathworks.com/help/matlab/matlab_external/matlab-support-for-interleaved-complex.html)，
错误使用 [mexErrMsgIdAndTxt](https://www.mathworks.com/help/matlab/apiref/mexerrmsgidandtxt.html) 返回 MATLAB；
在任何本地索引访问之前检查形状和范围。只使用 MATLAB 管理的临时分配，并在正常路径显式释放。

## 验证

普通单元测试不假定编译器存在，也不因缺少二进制而跳过；显式请求失败是被测试的能力合同。
`tests/native` 是额外强制的编译后验证，缺少内核直接失败。
验证包括复数、多字段、矩形 ghost 模板、重复关联、转置/伴随、空右端项、零算子、
损坏记录、紧预算、single/sparse 回退，以及原生入口的防御性检查。
独立安装验证在卸载前，按完整路径释放自己临时安装目录内加载的 MEX，避免 Windows
锁定 DLL；不使用全局 `clear mex`、`clear functions` 或清除调用者的类。
性能基准分别报告完整公共调用、准备成本、数值误差、输入不变性和原始样本；
原生代码的存在不自动构成提速证据。
