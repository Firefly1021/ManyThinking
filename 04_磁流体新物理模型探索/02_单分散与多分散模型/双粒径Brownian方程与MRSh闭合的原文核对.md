# 双粒径Brownian方程与MRSh闭合：原文核对

2026-10-25。回答“随流运动、磁场驱动转动和磁化闭合是否已有明确方程”。这些部分有明确的经典方程；没有必要从头发明磁化闭合。本记录给出原文定位、SI单位换算和两种粒径的逐组使用方式，不构造数值格式，不宣称已完成两相界面耦合。

## 1. 直接原始来源与实际读取

M. A. Martsenyuk, Yu. L. Raikher and M. I. Shliomis, *On the kinetics of magnetization of suspensions of ferromagnetic particles*, Sov. Phys. JETP **38**, 413--416 (1974). 俄文原版为Zh. Eksp. Teor. Fiz. 65, 834--841 (1973)。期刊英文原文：

https://jetp.ras.ru/cgi-bin/dn/e_038_02_0413.pdf

本轮从上述不带www的期刊域名成功下载4页原文，已读取全文提取文本，渲染并查看PDF第2--3页（期刊414--415页）的方程。此前web入口带www时出现超时，不代表原文不存在。下载记录及SHA-256见 [source-access-1974-mrsh.json](../05_物理文献与方程来源/磁化与热磁机制/source-access-1974-mrsh.json)。

关键定位：

- 式(7)：Brownian时间tau_B=3*eta*V/(kBT)。
- 式(10)、(14)：磁矩锁定颗粒、Néel时间远大于Brownian时间，且施加场远低于颗粒各向异性场的刚性磁矩范围。
- 式(12)、(15)--(16)：黏性转动力矩平衡与确定性取向转动。
- 式(17)--(19)：取向Fokker--Planck方程与Boltzmann平衡分布。
- 式(24)：平均磁化的一阶矩关系，依赖取向二阶矩。
- 式(25)：采用有效场分布假设后的非线性闭合。
- 式(27)--(28)：进一步接近平衡线性化后的纵、横向响应时间。这一步不能与非线性有效场闭合混同。

原文使用无显式mu0的磁单位约定。下文统一采用SI磁场H单位，Zeeman能为-mu0*moment*e dot h，所有换算明确保留mu0。

带流体局部转动的Brownian方程还可核对：P. Ilg, PRE 100, 022608 (2019), https://doi.org/10.1103/PhysRevE.100.022608 ，接受稿PDF第7页式(12)、(14)在tau_N趋于无穷时的刚性磁矩部分。本轮不恢复内部Néel翻转。

## 2. 材料范围和变量

两种粒径k=s,l；球形、稀释、刚性磁矩，忽略局部粒间关联。两组共享流体速度u和宏观Maxwell场h。忽略颗粒相对液体的平移滑移、磁泳和空间扩散，是当前最小版本的明确近似；不是由“粒径不同”或“稀释”自动推出的结论。若该近似不适合目标场梯度，需恢复相对通量。

先讨论磁性液相材料内部。n_k为数密度，mathfrak m_k为单颗粒磁矩，m_k为该组对单位材料体积磁化强度的贡献。定义

\[
M_{s,k}=n_k\mathfrak m_k,\qquad
\alpha_k=\frac{\mu_0\mathfrak m_k}{k_BT},\qquad
\chi_{L,k}=\frac{M_{s,k}\alpha_k}{3},
\]

\[
\zeta_{r,k}=6\eta V_{h,k},\quad
D_{r,k}=\frac{k_BT}{\zeta_{r,k}}=\frac1{2\tau_k},\quad
\tau_k=\frac{3\eta V_{h,k}}{k_BT},\quad
\Omega=\frac12\nabla\times u.
\]

alpha_k在本记录是有量纲的场系数，alpha_k*h才是无量纲Langevin向量。不要把alpha_k与某些文献用来记无量纲场强的alpha混同。

## 3. 随流平移及颗粒数量

在上述零相对通量近似下，颗粒中心位置X_k满足

\[
\dot X_k(t)=u(X_k(t),t).
\]

由粒子数量守恒得到

\[
\partial_t n_k+\nabla\cdot(n_ku)=0.
\]

这两式是明确的运动学近似及其连续性方程，不冒充1974静止均匀样品原文逐字给出的两相空间PDE。若div u=0且初始n_k在材料内部均匀，n_k沿材料轨迹保持常数，M_s,k也保持常数，因此材料内部可直接用给定的组分含量参数。

## 4. 场驱动转动与取向分布方程

设e属于S^2为颗粒磁矩的单位方向，omega_p,k为颗粒角速度。先写不含随机热力矩的过阻尼力矩平衡：

\[
\zeta_{r,k}(\omega_{p,k}-\Omega)
=\mu_0\mathfrak m_k\,e\times h,
\qquad \dot e=\omega_{p,k}\times e.
\]

因而确定性方向漂移为

\[
\dot e=\Omega\times e
+D_{r,k}\alpha_k(I-e\otimes e)h.
\]

此式是原文式(12)、(15)--(16)加入局部流体角速度并换成SI单位的写法；热转动通过下一式的球面扩散描述，不是被省略后声称不存在。

令f_k(x,e,t)为归一化条件取向分布，integral_S2 f_k de=1。沿载流轨迹使用Brownian取向方程，写成球面坐标无关形式：

\[
\partial_t f_k+u\cdot\nabla_x f_k
=-\nabla_{S^2}\cdot\left[
\left(\Omega\times e+D_{r,k}\alpha_k(I-e\otimes e)h\right)f_k
\right]+D_{r,k}\Delta_{S^2}f_k.
\]

三部分分别为局部流体转动、磁力矩导致的方向漂移、热涨落导致的转动扩散。与Ilg式(12)的Brownian部分在旋转算符表示下等价。一般空间输运写法来自本节已明示的随流运动假设，不额外声称整个两相系统已经由该论文推导。

磁化定义及精确第一矩（相对于此独立粒子取向模型）为

\[
m_k=M_{s,k}\int_{S^2}e f_k\,de,\qquad
S_k=\int_{S^2}e\otimes e\,f_k\,de,
\]

\[
(\partial_t+u\cdot\nabla)m_k-\Omega\times m_k
=-\frac{m_k}{\tau_k}
+\frac{M_{s,k}\alpha_k}{2\tau_k}(I-S_k)h.
\]

这里采用不可压、无相对通量，使D_t M_s,k=0。若颗粒数量存在源、扩散或相对迁移，不能未经修改保留这一材料形式。

## 5. 已有的非线性MRSh有效场闭合

1974原文的闭合假设：瞬时取向分布保持Boltzmann分布的形式，以一个由瞬时磁化确定的有效场向量代替真实场。记L(z)=coth(z)-1/z，在|m_k|<M_s,k内定义

\[
r_k=|m_k|/M_{s,k},\qquad
\xi_k=L^{-1}(r_k),\qquad
q_k=m_k/|m_k|.
\]

q_k只在m_k不为零处使用。闭合分布和其二阶矩为

\[
f_k^{\mathrm{EF}}(e)=\frac{\xi_k}{4\pi\sinh\xi_k}
\exp(\xi_k q_k\cdot e),
\]

\[
S_k^{\mathrm{EF}}(m_k)
=\frac{L(\xi_k)}{\xi_k}I
+\left(1-\frac{3L(\xi_k)}{\xi_k}\right)q_k\otimes q_k.
\]

代入第一矩，得到只含m_k的已闭合非线性磁化式：

\[
\boxed{
\begin{aligned}
(\partial_t+u\cdot\nabla)m_k-\Omega\times m_k
={}&-\frac{m_k}{\tau_k}
+\frac{M_{s,k}\alpha_k}{2\tau_k}
\bigg[
\left(1-\frac{L(\xi_k)}{\xi_k}\right)h\\
&\hspace{17mm}-\left(1-\frac{3L(\xi_k)}{\xi_k}\right)
(q_k\cdot h)q_k
\bigg],\qquad k=s,l.
\end{aligned}}
\]

这是原文有效场假设和式(24)--(25)以磁化量、SI单位改写后的形式；逐组用于两类独立颗粒，再在共同宏观磁场中耦合。不声称1974原文已经包含完整双粒径两相流模型。xi_k、q_k和S_k都是磁化量的代数函数，不增加它们的演化方程。

在m_k=0处，取L(xi_k)/xi_k=1/3，含q_k的系数取连续极限0，源项为chi_L,k*h/tau_k。有效场闭合是近似闭合，不是任意非平衡分布的一阶矩严格自治方程，也不是S_k=I/3的弱场截断。

可以直接检查：

- h=0时，源为-m_k/tau_k。
- 静态无流动时，m_eq,k=M_s,k*L(alpha_k*|h|)*h/|h|是平衡解，保留饱和。
- m_k与alpha_k*h均小时，恢复线性Debye极限。
- 取向二阶矩在闭合下仍具有迹1和非负特征值。

## 6. 原文还给出了更简单的近平衡形式

当磁化接近给定场的平衡值时，原文式(27)--(28)给出

\[
\tau_{\parallel,k}
=\tau_k\frac{\xi_{H,k}L'(\xi_{H,k})}{L(\xi_{H,k})},
\qquad
\tau_{\perp,k}
=\tau_k\frac{2L(\xi_{H,k})}{\xi_{H,k}-L(\xi_{H,k})},
\qquad \xi_{H,k}=\alpha_k|h|.
\]

这里xi_H由实际磁场给出，上一节xi由瞬时磁化反演，两者不能混用。近平衡不等于弱场；可以有较强实际场，但磁化偏离其平衡值必须小。不能将此线性化模型直接宣称适用于任意快速加场、转向或远离平衡过程。

## 7. 对本研究的直接意义

随流运动、磁力矩驱动转动、Brownian取向分布、非线性MRSh闭合均有明确方程。我们可以先采用既有闭合，而非把“重新发明磁化闭合”当作双粒径两相研究的前提。两组仍共享总磁化m_s+m_l产生的宏观磁场；具体边界和外场按实际两相几何处理。

后续属于我们要完成的工作是：选择目标材料适用的闭合范围，明确界面附近颗粒含量及其与相场的关系，并推导与流体力、相场动力学相容的完整耦合。当前记录没有把D_t n_k=0与人为设n_k=n_f,k*theta(Phi)同时强加；后者在质量守恒Allen--Cahn框架下通常需要额外物理解释，不能视为前者的恒等结果。
