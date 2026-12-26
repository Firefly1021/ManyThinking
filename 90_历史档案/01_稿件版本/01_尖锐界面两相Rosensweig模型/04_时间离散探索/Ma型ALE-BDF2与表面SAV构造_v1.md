> **已撤出当前工作基线（2026-11-02 用户纠正）。** 本文混用了旧聊天附件和用户现已要求忽略的 THE_ZEC_METHODS 文件，不能作为当前稿件的构造、结论或求解成本依据。当前唯一模型稿件及其已核对结构见同目录《[2026-11-02_模型方程与离散空间核对](2026-11-02_模型方程与离散空间核对.md)》。本文仅保留为旧推导记录，不据此延续辅助变量方程。

# Ma 型 ALE 传递、BDF2、表面 SAV 与 Rosensweig ZEC：第一轮理论构造

日期：2026-11-02。本文只作理论推导，没有运行数值试验、算例或程序验证。

## 0. 采用的方案和结论范围

本次采用预测终点网格、共同传递 BDF2 历史、表面 SAV、完整向量界面运动方案。保持原 Maxwell 界面条件 (D)，不采用磁化输运型 Kelvin 力改写。磁势采用全局连续 P2、零均值空间；微旋转与磁化使用原来的分相空间。没有加入相场、重力、磁矢势或 RT/Nedelec 后处理。

本稿给出：四个场的能量非扩张传递；预测网格上的完整线性候选系统；全部磁功的 ZEC 配对；跨网格 BDF2 修正能量估计；两个标量的消元及实际全局求解次数。

结论是**代数能量结构构造**，不能据此声称预测、传递、重映射后的整个方法已经严格二阶。角动量原有的界面功完整保留；若该物理界面闭合尚未确定，则全系统无外部界面功的耗散定理仍然是条件性的。

来源：

- 用户稿件《A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model(6).pdf》，SHA-256 `0870B08EA69814D63DFF7824A9FE1F31B7E935840695E591ABE839E48FB4B10A`。
- Shu Ma, *High-order energy diminishing ALE-SAV finite element methods for two-phase Navier–Stokes flow*, arXiv:2609.35590v1，https://arxiv.org/html/2609.35590 。借用其半密度传递和表面 SAV 思想；该文采用 CN，以下 BDF2 扩展和磁场传递不是其定理。
- 当前权威 ZEC 源稿 `D:\BaiduNetdiskDownload\THE_ZEC_METHODS_revised_v7_source\THE_ZEC_METHODS_revised_v7.tex`，本轮完整读取，SHA-256 `C23BBEA2D01E3894B0FF007D65DBC77D7754F1FF7AEEEA9F46E1289DC0E908FA`。只采用其微旋转平方配对与标量响应组织，不移植其相场模型、Kelvin 改写或场重构。

## 1. 固定本步所有已知几何

用共同界面节点标签表示 X^n 和 X^{n-1}，例如取预测终点 X^#=2X^n-X^{n-1}。用原来的线性弹性位移方程延拓，得到已知预测网格 T^#。只接受保持相标签、正 Jacobian、固定连通性及外壁约束的映射。

本步求解均在 T^# 上。材料系数 rho, zeta, nu, nu_r, eta_s, eta, chi 取预测相区域上的物理值，保证 rho,zeta>0、nu>0、nu_r,eta_s,eta>=0、0<=chi<=chi_f。不要直接外推材料跳跃值而失去非负性。

已知对流网格速度 a^# 与最终更新网格的位移不同。可在预测网格上对外推界面速度作线性弹性延拓，满足外壁无穿透。它不含本步 X^{n+1}。否则 a^# 与本步磁场的乘积会使所谓线性格式重新变成非线性。

以下体积分都在预测网格相区域求和，界面积分都在 Gamma^#；省略这些积分下标。a^# 在本步固定。所有星号场是两个已传递历史的同一二阶外推 f^*=2f_0-f_{-1}。界面位置按共同标签回拉，不作半密度缩放。

## 2. 四个场的传递及 BDF2 历史

设 F:s->t 是已知相保持 ALE 映射，J=det DF>0。半密度复合是 [J^{-1/2}f_s] o F^{-1}。rho 与 zeta 沿相标签保持不变。

对速度，令目标场 v_t 满足

$$
(\rho_t v_t,z_t)=(\rho_t[J^{-1/2}v_s]\circ F^{-1},z_t).
$$

测试空间可取目标网格的弱无散速度子空间；实现是一个含压力乘子的质量投影问题。微旋转在分相、外壁零迹空间内作 zeta 加权质量投影；磁化在分相空间内作普通质量投影。三者均线性、能量非扩张，不要求将分相场改为跨界面连续场。

磁势不能直接照搬标量 L2 投影。给定全局磁势 phi_s，求目标全局 phi_t in S_h^{2,t} cap L_0^2(Omega)，使

$$
(\nabla\phi_t,\nabla\psi_t)
=([J^{-1/2}\nabla\phi_s]\circ F^{-1},\nabla\psi_t)
\quad\forall\psi_t\in\mathcal H_h^t. \tag{2.1}
$$

取 psi_t=phi_t，使用 Cauchy-Schwarz 和变量替换，得到

$$
\|\nabla\phi_t\|^2\le
\|[J^{-1/2}\nabla\phi_s]\circ F^{-1}\|^2
=\|\nabla\phi_s\|^2. \tag{2.2}
$$

这是一个全局标量椭圆问题。它不增加独立磁场未知量，输出仍为梯度场。它只保证磁场能量非扩张，**不同时保证传递后的磁化和磁势满足原离散静力约束**。本方案采用演化型磁势方程，不能再附加一个未经证明相容的静力方程。

对 f=u,w,m,h，在实际网格 T^n 上存储 f^n 与 f_old^n。h 的两个历史均由全局磁势的梯度表示。先用相同的相应场传递从 n 到 # 得到 f_0 和 f_{-1}；定义

$$
D_2F=\frac{3F-4f_0+f_{-1}}{2\Delta t}.
$$

求解、生成实际新网格后，用同一输出传递更新

$$
f^{n+1}=\mathscr T_{\#\to n+1}F,
\qquad f_{old}^{n+1}=\mathscr T_{\#\to n+1}f_0. \tag{2.3}
$$

每个场使用自己的目标空间和能量权重；“同一传递”指同一场的当前量与历史量共享同一个线性映射。不能把不同来路的历史分别投影后，直接假定它们的 BDF2 组合仍受控制。

记权重 c 分别为 rho、zeta、mu/chi_f、mu，定义

$$
G_{f,c}^n=\frac14\{\|f^n\|_c^2+\|2f^n-f_{old}^n\|_c^2\}.
$$

线性性、非扩张性和标准 BDF2 恒等式给出

$$
(cD_2F,F)\ge
\frac{G_{f,c}^{n+1}-G_{f,c}^n}{\Delta t}
+\frac1{4\Delta t}\|F-2f_0+f_{-1}\|_c^2. \tag{2.4}
$$

同一不等式因此覆盖动能、角动能、磁化能和磁场能。

## 3. 将表面 SAV 展开为可装配方程

令 R^#=sqrt(gamma |Gamma^#|+C_0)>0。允许的界面向量空间包含外壁接触节点的切向运动约束。先求已知表面载荷 g^#，使

$$
\langle g^\#,Y\rangle
=\frac\gamma{R^\#}\langle\nabla_s\operatorname{id},\nabla_sY\rangle
\quad\forall Y\text{ 属于允许的界面向量空间}. \tag{3.1}
$$

这只是已知面积变分的表面质量表示。动量方程使用 r<g^#,v>，不把面积变分另作不同的离散。

界面和标量方程为

$$
\langle D_2X,Y\rangle=\langle U,Y\rangle,
\qquad D_2r=\tfrac12\langle g^\#,D_2X\rangle, \tag{3.2}
$$

其中 D_2X=(3X-4X^n+X^{n-1})/(2dt)，历史位置经共同标签表示在预测界面上。取 Y=g^#，得到

$$
r\langle g^\#,U\rangle=2rD_2r. \tag{3.3}
$$

不需要令高次磁界面功密度属于界面测试空间。这里不存在单独的磁界面校正。

对开界面，(3.1) 直接使用面积的一阶变分，不通过分部积分擅自丢掉接触线功。连续 90 度接触与壁面切向允许位移相容。离散代数能量证明采用同一受约束表面空间；它不证明每个新网格都逐点精确保持 90 度。

## 4. 原 ALE 磁势方程的连续零功

本节先用连续变量。将磁势方程的时间项写成

$$
(\partial_t^\bullet h+\tfrac12(\nabla\cdot a)h,\nabla\psi).
$$

相应的其余磁耦合项，逐项为

$$
\begin{aligned}
&-(((u-a)\cdot\nabla)m,\nabla\psi)+(w\times m,\nabla\psi)\\
&+((\nabla\cdot a)(h+m-h_a),\nabla\psi)
-(((h+m-h_a)\cdot\nabla)a,\nabla\psi)\\
&-\tfrac12((\nabla\cdot a)h,\nabla\psi)
-((a\cdot\nabla)h_a,\nabla\psi).
\end{aligned} \tag{4.1}
$$

磁势右端变为 (partial_t h_a+varsigma^{-1}h_a,grad psi)。特别注意 (4.1) 的负半散度项：半密度时间传递已经包含正半散度，不能重复计算或漏算。

Maxwell 动量功、微旋转磁功、mu 倍的 (4.1) 自测试之和是

$$
\begin{aligned}
&\mu(((h+m)\cdot\nabla)u,h)-\tfrac\mu2((\nabla\cdot u)h,h)
-\mu\langle(h_a\cdot n)h,u\rangle_{\partial\Omega}\\
&-\mu(m\times h,w)\\
&-\mu(((u-a)\cdot\nabla)m,h)+\mu(w\times m,h)\\
&+\mu((\nabla\cdot a)(h+m-h_a),h)
-\mu(((h+m-h_a)\cdot\nabla)a,h)\\
&-\tfrac\mu2((\nabla\cdot a)h,h)-\mu((a\cdot\nabla)h_a,h).
\end{aligned} \tag{4.2}
$$

在连续不可压、相对界面法向速度为零、外壁无穿透及磁场/外场的梯度结构下，分相整理 (4.2) 等于

$$
\mu(h+m-h_a,\nabla[(u-a)\cdot h]). \tag{4.3}
$$

对满足全局磁静力约束的光滑解，(4.3) 为零。这只用于连续等价性；离散能量证明不要求离散 (4.2) 为零。

下面用 ZEC 标量 Q 在离散中承接 (4.2) 的全部功，而不是再把它拆成磁界面跳跃。

## 5. 预测网格上的完整候选方程

待求 U,p,W,M,Phi,X,r,Q，其中 H=grad Phi，Phi 是全局 P2 零均值磁势。全部星号量和 a^# 已知。以下 a 表示本步已知 a^#，h_a 及其显式 Eulerian 时间导数在本步终点/预测网格上给定。

动量方程：

$$
\begin{aligned}
&(\rho D_2U,v)
+\tfrac12(\rho((u^*-a)\cdot\nabla)U,v)
-\tfrac12(\rho((u^*-a)\cdot\nabla)v,U)\\
&+2(\nu DU,Dv)+(\nu_r\nabla\times U,\nabla\times v)
-(p,\nabla\cdot v)+r\langle g^\#,v\rangle\\
&=Q\{2(\nu_rw^*,\nabla\times v)
-\mu(((h^*+m^*)\cdot\nabla)v,h^*)\\
&\hspace{35mm}+\tfrac\mu2((\nabla\cdot v)h^*,h^*)
+\mu\langle(h_a\cdot n)h^*,v\rangle_{\partial\Omega}\},\\
&(\nabla\cdot U,q)=0.
\end{aligned} \tag{5.1}
$$

微旋转方程：

$$
\begin{aligned}
&(\zeta D_2W,z)
+\tfrac12(\zeta((u^*-a)\cdot\nabla)W,z)
-\tfrac12(\zeta((u^*-a)\cdot\nabla)z,W)\\
&+2(\eta_sDW,Dz)+(\eta\nabla\cdot W,\nabla\cdot z)
+4(\nu_rW,z)\\
&-\langle(2\eta_sDW+\eta(\nabla\cdot W)I)_1\nu,z_1\rangle_{\Gamma^\#}
+\langle(2\eta_sDW+\eta(\nabla\cdot W)I)_2\nu,z_2\rangle_{\Gamma^\#}\\
&=Q\{2(\nu_r\nabla\times u^*,z)+\mu(m^*\times h^*,z)\}.
\end{aligned} \tag{5.2}
$$

上述角动量界面项不得在没有物理闭合依据时删除。若既定模型给出能量相容的自然边界处理，应以其相应弱式实现；这里暂完整保留。

磁势方程：

$$
\begin{aligned}
&(D_2H,\nabla\psi)+\varsigma^{-1}((1+\chi)H,\nabla\psi)\\
&=(\partial_t h_a+\varsigma^{-1}h_a,\nabla\psi)\\
&\quad+Q\{(((u^*-a)\cdot\nabla)m^*,\nabla\psi)
-(w^*\times m^*,\nabla\psi)\\
&\qquad-((\nabla\cdot a)(h^*+m^*-h_a),\nabla\psi)
+(((h^*+m^*-h_a)\cdot\nabla)a,\nabla\psi)\\
&\qquad+\tfrac12((\nabla\cdot a)h^*,\nabla\psi)
+((a\cdot\nabla)h_a,\nabla\psi)\}.
\end{aligned} \tag{5.3}
$$

D_2H=(3 grad Phi-4h_0+h_{-1})/(2dt)，两个历史由 (2.1) 给出。这里既不测试离散磁化方程的 h，也不要求 h 属于磁化空间。

磁化方程：

$$
\begin{aligned}
&(D_2M,l)
+\tfrac12(((u^*-a)\cdot\nabla)M,l)
-\tfrac12(((u^*-a)\cdot\nabla)l,M)\\
&+\varsigma^{-1}(M,l)-(w^*\times M,l)
=\varsigma^{-1}(\chi H,l).
\end{aligned} \tag{5.4}
$$

这里输运保持纯反对称，旋转保留 w^* cross M 的局部反对称结构，二者自测试贡献为零，不需要再放进 ZEC。

表面方程采用 (3.2)。最后的标量方程为

$$
\begin{aligned}
D_2Q+8(\nu_rw^*,w^*)Q
={}&8(\nu_rw^*,W)+2(\nu_rw^*,\nabla\times U)
-2(\nu_r\nabla\times u^*,W)\\
&+\mu(((h^*+m^*)\cdot\nabla)U,h^*)
-\tfrac\mu2((\nabla\cdot U)h^*,h^*)\\
&-\mu\langle(h_a\cdot n)h^*,U\rangle_{\partial\Omega}
-\mu(m^*\times h^*,W)\\
&-\mu(((u^*-a)\cdot\nabla)m^*,H)+\mu(w^*\times m^*,H)\\
&+\mu((\nabla\cdot a)(h^*+m^*-h_a),H)
-\mu(((h^*+m^*-h_a)\cdot\nabla)a,H)\\
&-\tfrac\mu2((\nabla\cdot a)h^*,H)
-\mu((a\cdot\nabla)h_a,H).
\end{aligned} \tag{5.5}
$$

Q^0=1。其余物理初值保持一般相容初值；不设非磁相 m_0 或 w_0 为零。初始磁势由原全局静力约束确定。

## 6. 连续扩展的相容性：不循环假设 Q=1

将上述时间离散退回连续半密度形式、星号退回当前场。由 (4.2)-(4.3)，标量方程化为

$$
\partial_t(Q-1)+8(\nu_rw,w)(Q-1)
=\mu(h+m-h_a,\nabla[(u-a)\cdot h]). \tag{6.1}
$$

对于随 ALE 输运的测试函数 psi，用磁势方程与磁化方程相加，得到

$$
\frac{d}{dt}(h+m-h_a,\nabla\psi)
+\varsigma^{-1}(h+m-h_a,\nabla\psi)
=(1-Q)\,[\text{式 (4.1) 的完整表达}]. \tag{6.2}
$$

因此 Q-1 与磁静力约束缺陷组成齐次耦合系统。对足够光滑的系数，在该输运/对偶系统具有唯一性时，初始 Q-1=0 和静力缺陷为零推出二者始终为零。此时 r=sqrt(gamma|Gamma|+C0)，所有物理方程恢复。

这给出了连续等价性的形式论证；若写成严格函数空间定理，还需要明确 (6.1)-(6.2) 的对偶空间及唯一性假设。不能仅说“原模型上零功，所以扩展系统自动等价”。离散层面不强制 Q=1，也不强制静力缺陷逐步为零。

## 7. 预测网格上的能量配对

在 (5.1)-(5.4) 中分别取

$$v=U,\quad q=p,\quad z=W,\quad \psi=\mu\Phi,\quad l=\mu M/\chi_f,$$

将 (5.5) 乘以 Q，表面方程给出 2rD_2r。所有乘 Q 的磁应力、外壁磁功、磁转矩、磁势 ALE 几何项逐项抵消；不需要它们在离散下组成零功。

微旋转项保留为两个非负平方：

$$
\begin{aligned}
&\|\sqrt{\nu_r}\nabla\times U\|^2+4\|\sqrt{\nu_r}W\|^2
+8Q^2\|\sqrt{\nu_r}w^*\|^2\\
&\quad-4Q(\nu_rw^*,\nabla\times U)-8Q(\nu_rw^*,W)\\
&=\|\sqrt{\nu_r}(\nabla\times U-2Qw^*)\|^2
+4\|\sqrt{\nu_r}(W-Qw^*)\|^2.
\end{aligned} \tag{7.1}
$$

磁弛豫项满足

$$
\begin{aligned}
&\frac\mu\varsigma\{\|H\|^2+\|\sqrt\chi H\|^2
+\chi_f^{-1}\|M\|^2-\chi_f^{-1}(\chi H,M)\}\\
&\quad\ge\frac\mu\varsigma\|H\|^2
+\frac\mu{2\varsigma}\|\sqrt\chi H\|^2
+\frac\mu{2\chi_f\varsigma}\|M\|^2,
\end{aligned} \tag{7.2}
$$

只使用 0<=chi<=chi_f。

原有角动量界面功在等式右端为

$$
\begin{aligned}
&\langle(2\eta_sDW+\eta(\nabla\cdot W)I)_1\nu,W_1\rangle_{\Gamma^\#}\\
&\quad-\langle(2\eta_sDW+\eta(\nabla\cdot W)I)_2\nu,W_2\rangle_{\Gamma^\#}.
\end{aligned} \tag{7.3}
$$

这一项不是新产生的磁界面项。本文不将它塞入 ZEC，也不自行设其为零。

## 8. 跨网格完整修正能量不等式

定义

$$
\begin{aligned}
\mathcal E^n={}&G_{u,\rho}^n+G_{w,\zeta}^n+G_{m,\mu/\chi_f}^n+G_{h,\mu}^n\\
&+\tfrac12\{(r^n)^2+(2r^n-r^{n-1})^2\}
+\tfrac14\{(Q^n)^2+(2Q^n-Q^{n-1})^2\}.
\end{aligned} \tag{8.1}
$$

可以减去常数 C0+1/2，不影响以下差分。注意能量含全局梯度场 H，没有将磁能并入表面 SAV。

令 N^{n+1} 为四个场在 (2.4) 中的非负二阶差分项之和，再加

$$
\frac{|r-2r^n+r^{n-1}|^2}{2dt}
+\frac{|Q-2Q^n+Q^{n-1}|^2}{4dt}.
$$

结合传入和传出时的非扩张性，得到

$$
\begin{aligned}
&\frac{\mathcal E^{n+1}-\mathcal E^n}{dt}+N^{n+1}
+2\|\sqrt\nu DU\|^2+2\|\sqrt{\eta_s}DW\|^2
+\|\sqrt\eta\nabla\cdot W\|^2\\
&+\|\sqrt{\nu_r}(\nabla\times U-2Qw^*)\|^2
+4\|\sqrt{\nu_r}(W-Qw^*)\|^2\\
&+\frac\mu{2\varsigma}\|H\|^2
+\frac\mu{2\varsigma}\|\sqrt\chi H\|^2
+\frac\mu{2\chi_f\varsigma}\|M\|^2\\
&\le \mu\varsigma\|\partial_t h_a\|^2
+\frac\mu\varsigma\|h_a\|^2
+\text{式 (7.3) 的原有角动量界面功}.
\end{aligned} \tag{8.2}
$$

外场输入用两次 Young 不等式，每次消耗 mu/(4 varsigma)||H||^2。没有磁法向通量强连续、没有把高次磁界面功拿去作运动方程测试，也没有用网格弹性双线性形式冒充物理耗散。

若原模型的角动量界面闭合使 (7.3) 为零或有给定能量上界，(8.2) 就给出相应全系统估计。否则只能报告“磁耦合及几何部分已经闭合，原角动量界面功仍待物理闭合”。

## 9. 真实求解顺序与标量分母

由表面方程直接消元：

$$
r=\frac{4r^n-r^{n-1}}3+\frac{dt}{3}\langle g^\#,U\rangle. \tag{9.1}
$$

代入动量方程得到已知的正半定秩一修正

$$\frac{dt}{3}\langle g^\#,U\rangle\langle g^\#,v\rangle.$$

各块因此具有仿射响应

$$
(U,p)=(U_0^{resp},p_0^{resp})+Q(U_1^{resp},p_1^{resp}),
\quad W=W_0^{resp}+QW_1^{resp},
\quad\Phi=\Phi_0^{resp}+Q\Phi_1^{resp}.
$$

每一块为两个右端、同一个系数矩阵。磁势先解出后，磁化方程仍然是两个相同矩阵的响应求解。实际上 (5.5) 不含当前 M，因此可先求 Q，再只解一次磁化方程。

将 U、W、Phi 的响应代入 (5.5)，得一个标量线性方程 alpha Q=beta。若角动量界面处理是能量相容/非负的，则令历史和非辅助源项为零、固定 Q=1，利用上述能量配对可证明 alpha>=3/(2dt)>0。这个论证不能在未闭合的角动量边界形式上无条件使用。

一个时间步的主要物理场求解成本为：

1. 两个完整速度-压力混合响应，共用矩阵（含表面秩一项）；不是把压力单独显式求出。
2. 两个微旋转响应，共用矩阵；其可解性依赖采用的角动量界面闭合。
3. 两个全局磁势椭圆响应，共用矩阵。
4. 一个标量 Q 方程。
5. 一个磁化线性问题；也可提前求两响应。
6. 由 (9.1) 恢复 r，再由表面质量方程恢复 X。

此外还有：已知表面载荷的质量问题、各历史的传入/传出问题、预测及最终弹性网格问题。尤其每个梯度场的传递 (2.1) 都是全局标量椭圆问题；按最直接实现，两次传入加两次传出就是每步四个额外磁势传递右端。它们不能被“一个辅助标量”这个说法隐去。

## 10. 目前仍不能越过的边界

- 连续等价性目前为光滑解下的缺陷传播论证；要成为严格定理需明确相关对偶空间及唯一性。
- (8.2) 是实际跨网格的全离散代数估计，不等于完成严格二阶一致性或收敛证明。BDF2 差分本身二阶，并不足以证明预测-投影-输出整条链二阶。不能把 Ma 的 CN 定理作为这一点的证明。
- 启动需要一个同结构的一阶步获得 n=1 数据（用于形式二阶起步），也需要对预测网格有效性作条件限制；这里只给出 n>=1 的主步。
- 原始角动量界面功没有被自动解决。一般初值、非磁相非零初始微旋转/磁化均予保留。
- 传递后的磁静力代数约束没有被证明精确保持；演化型磁势与原约束的离散一致性需要另行审视，不能再附加一个导致过定的方程。
- 修正能量包括 r 和 Q 的 BDF2 二次型，不是物理面积和 Q恒等于1的逐步恒等式。

本轮得到的实际结果是：**按所选新方案，磁场梯度能也能进入共同历史传递；原 Maxwell/ALE 磁功能通过一个明确的 ZEC 方程闭合；表面 SAV 与微旋转平方耗散可以同时保留；物理场可按固定次数线性响应顺序求解。**最终全系统物理闭合、时间一致性和实际求解成本的上述边界保持明确。
