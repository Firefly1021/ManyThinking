# 圆周窄带上的最近点拉回 FEEC 构造

日期：2026-10-27。

本笔记给出精确圆几何上的连续构造、张量积有限元复形、矩阵恒等式和可复现核验。独立自由度位于角向/法向乘积网格；未构造原始非贴体 Cartesian 节点自由度上的同等算法。这里的圆模型不是新颖性结论，也不是一般曲面或一般非贴体网格的定理。

## 1. 几何及 CAN

令曲面为单位圆，法向坐标为 s，径向坐标为 r=1+s，|s|<delta<1。

\[
F(\theta,s)=(1+s)(\cos\theta,\sin\theta),\qquad
cp(F(\theta,s))=F(\theta,0).
\]

标量 CAN 是 U(F(theta,s))=u(theta)。拉回的一阶形式是 a(theta)dtheta，其欧氏向量表示为 a(theta)e_theta/r；不应把其向量分量逐个固定为法向常数。

## 2. 固定宽窄带中的欧氏内积会改变扩散速度

把 CAN 标量空间直接代入普通欧氏窄带 Galerkin 热方程，有

\[
\int_{\Omega_\delta}UV\,dx=2\delta\int_0^{2\pi}uv\,d\theta,
\]
\[
\int_{\Omega_\delta}\nabla U\cdot\nabla V\,dx
=\log\frac{1+\delta}{1-\delta}\int_0^{2\pi}u_\theta v_\theta\,d\theta.
\]

于是 u_t=epsilon*c_delta*u_theta_theta，其中

\[
c_\delta=\frac{1}{2\delta}\log\frac{1+\delta}{1-\delta}
=1+\frac{\delta^2}{3}+O(\delta^4).
\]

这不否定随网格收缩窄带的可行性；它说明固定带宽时，CAN 空间加能量稳定并不足以保证目标扩散系数正确。delta=0.2 时 c_delta=1.0136627702704104。

## 3. 用乘积度量定义内积

在(theta,s)坐标使用乘积度量 g_*=dtheta^2+ds^2。归一化乘积体积为 dtheta ds/(2delta)。以欧氏 dx=r dtheta ds 表示，标量内积为

\[
(U,V)_0=\frac1{2\delta}\int_{\Omega_\delta}r^{-1}UV\,dx.
\]

对切向一阶形式 alpha=a dtheta、beta=b dtheta，令 alpha_E^sharp、beta_E^sharp 表示欧氏向量表示，则

\[
(\alpha,\beta)_1
=\frac1{2\delta}\int_{\Omega_\delta}
r\,\alpha_E^\sharp\cdot\beta_E^\sharp\,dx
=\frac1{2\delta}\int ab\,d\theta ds.
\]

一般形式 alpha=a dtheta+b ds 的内积直接在乘积坐标中按系数定义。切向扩散双线性型对应 r 加权欧氏切向梯度；法向方向的权重不同，不能对所有分量统一乘 r。

可选择完整窄带算子

\[
L=\varepsilon\partial_{\theta\theta}+\gamma\partial_{ss},\qquad
\partial_sU|_{s=\pm\delta}=0,\quad\gamma\ge0.
\]

gamma 是针对非 CAN 分量的法向正则化，不是目标曲面扩散系数。CAN 初值的解与 gamma 无关。此处

\[
\partial_sL=L\partial_s
\]

为内部微分表达式的恒等式；边界条件及相应约束演化定义域需一起考虑。以下离散矩阵恒等式不依赖模糊的连续定义域推断。

## 4. 明确的有限元复形

theta 方向取周期分片线性 A_h^0 与分片常数一阶形式 A_h^1；s 方向取连续分片线性 R_h^0 与分片常数一阶形式 R_h^1。

\[
V_h^0=A_h^0\otimes R_h^0,
\]
\[
V_h^1=(A_h^1\otimes R_h^0)d\theta
\oplus(A_h^0\otimes R_h^1)ds,
\]
\[
V_h^2=(A_h^1\otimes R_h^1)d\theta\wedge ds.
\]

物理环域上的空间由 F^{-1} 的拉回定义。零阶自由度是顶点值，一阶自由度是有向边积分，二阶自由度是有向单元积分。标量自由度 U_{k,j} 先按法向层 k 再按角向节点 j 排列。

设 B_theta 是周期边-点关联矩阵，B_s 是区间边-点关联矩阵。它们作用于节点值给出有向边端点差（一阶形式边积分），不含除以边长的系数。

\[
B_0=\begin{bmatrix}I_r\otimes B_\theta\\ B_s\otimes I_\theta\end{bmatrix},
\qquad
B_1=\begin{bmatrix}-B_s\otimes I_{e\theta}&I_{es}\otimes B_\theta\end{bmatrix}.
\]

由 Kronecker 乘积规则，B_1 B_0=0。

对足够光滑的函数和形式，由顶点值/边积分/单元积分定义的标准插值满足 d I_h^k=I_h^{k+1}d。这是 Stokes 公式的直接结果。本笔记未把该光滑插值声明为完整 Hilbert 空间上的一致有界投影。

## 5. 离散 CAN 与扩散

定义

\[
E_h=\mathbf1_r\otimes I_\theta,\qquad D_h=B_s\otimes I_\theta.
\]

连通法向网格使

\[
D_hE_h=0,\quad\ker D_h=\operatorname{Ran}E_h,
\quad\dim\ker D_h=n_\theta.
\]

令 M_theta、M_s 为标准一维连续线性质量矩阵；H_theta、H_s 为一阶形式边积分基的质量矩阵，即对角元分别为角向/法向边长的倒数。记

\[
K_\theta=B_\theta^TH_\theta B_\theta,\quad
K_s=B_s^TH_sB_s,
\]
\[
A_\theta=M_\theta^{-1}K_\theta,\quad A_s=M_s^{-1}K_s.
\]

省略共同的 1/(2delta) 因子后，完整矩阵为

\[
M=M_s\otimes M_\theta,\qquad
K=\varepsilon M_s\otimes K_\theta+\gamma K_s\otimes M_\theta,
\]
\[
L_h=-M^{-1}K
=-\varepsilon I_r\otimes A_\theta-\gamma A_s\otimes I_\theta.
\]

由于 B_s*1=0，有

\[
L_hE_h=E_h(-\varepsilon A_\theta).
\]

进一步设

\[
A_s^1=B_sM_s^{-1}B_s^TH_s,
\quad
\mathcal K_h=-\varepsilon I_{es}\otimes A_\theta-\gamma A_s^1\otimes I_\theta.
\]

则利用 B_s A_s=A_s^1 B_s，得到完整约束演化关系

\[
D_hL_h=\mathcal K_hD_h.
\]

这同时落实了复形的零复合结构和 CAN 的不变性，二者没有被混为一个性质。

## 6. 全离散能量与求解组织

Crank-Nicolson 为

\[
M\frac{U^{n+1}-U^n}{\tau}+KU^{n+1/2}=0.
\]

M 正定、K 对称半正定，直接得到

\[
\frac{\|U^{n+1}\|_M^2-\|U^n\|_M^2}{2\tau}
+(U^{n+1/2})^TKU^{n+1/2}=0.
\]

常数向量在 K 的核中，因此乘积加权离散质量守恒。若 U^n=E_h c^n，则完整 CN 系统的唯一解是 U^{n+1}=E_h c^{n+1}，其中

\[
M_\theta\frac{c^{n+1}-c^n}{\tau}
+\varepsilon K_\theta c^{n+1/2}=0.
\]

实际只需推进 n_theta 个系数，不应重复求解 n_r 层相同数据。固定曲面上的 Cartesian 采样值可写为 R_h c，其中 R_h 由角向分片线性基在 cp(x_i) 处的值预计算；R_h 是输出/评价映射，不是每一步必需的 CAN 修正。若应用要求每步形成所有背景节点值，这个稀疏矩阵乘的成本仍需计算。

在 CAN 子空间上，欧氏面积意义的质量归一化后也恢复圆周质量，因为 U 不依赖 s；这里的全空间稳定性使用上述乘积加权能量。

## 7. 可复现核验及范围

运行同目录 prototype.py，生成 verification.json。代码只依赖 NumPy。

结构核验使用 24 个角向节点、5 个非均匀法向层，共 120 个标量自由度，CAN 空间维数 24，约束秩 96。检查 B_1 B_0、D_h E_h、两种交换关系、完整 CN 与约化 CN 一致性、CN 能量恒等式、质量及带法向扰动的能量耗散。

收敛实验使用 epsilon=0.3、T=0.4、初值 cos(theta)+0.25 sin(2theta)，精确解为 exp(-epsilon*t)cos(theta)+0.25exp(-4epsilon*t)sin(2theta)。角向节点数 24、48、96、192；时间步随角向网格加密，报告的是同时细化时空的 L2 误差及观测阶，不是单独空间误差或误差定理。

本构造说明：通过法向/切向乘积复形及配套 Hodge 内积，能同时实现 CAN 不变性、正确圆周扩散和能量稳定。它在 CAN 子空间上约化为周期一维有限元，不构成新颖性或优于经典 CPM 的成本证据。尚需完成的是：在原非贴体背景网格自由度上，如何局部实现同样的几何相容结构，或说明采用此拉回系数表示的实际成本优势。

理论工具来源：Arnold, Falk, Winther, Finite element exterior calculus: from Hodge theory to numerical stability, https://arxiv.org/abs/0906.4325 。本文的环域权重、矩阵构造和验证为本次推导；不将标准 FEEC 结果视为已经解决一般 Cartesian CAN 构造。
