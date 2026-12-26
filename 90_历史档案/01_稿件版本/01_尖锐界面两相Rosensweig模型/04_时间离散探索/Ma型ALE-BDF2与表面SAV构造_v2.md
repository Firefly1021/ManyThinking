# 基于当前 Rosensweig 稿件的 Ma 型 ALE–BDF2–SAV 构造

2026-11-02。只作理论推导，未进行算例、程序验证或误差分析。

模型唯一依据为用户指定的《A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model》PDF：

D:\CelianFile\CelianFile\About FHD Work\A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model\build\A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model.pdf

本轮重新读取的 SHA-256：6213AACEED72E78242D69419EBE3DAEC842FEC8BDFB46F7FEC22B4E86DAD7A0C。该文件在上一轮核对后已有更新。本文不使用 THE_ZEC_METHODS 文件或 v1 中从其他文件导入的方程。

方法参考：[Ma, High-order energy diminishing ALE-SAV finite element methods for two-phase Navier–Stokes flow](https://arxiv.org/html/2609.35590)，§3.2–3.4，半密度传递、表面 SAV。其时间格式为 CN。下文 BDF2、磁势梯度传递和 Rosensweig 标量方程在此重新推导。

## 1. 连续磁功的准确范围

保留稿件完整 Maxwell 界面应力、全局连续 P2 磁势、分相微旋转及磁化空间。采用稿件第6页实际调用的角动量通量平衡；结合非磁相 ηs=η=0，两侧牵引为零，不另加微旋转连续条件。一般相容初始磁化及微旋转均保留。

记 h=∇φ。由 ∇∂t•φ−(∇a)ᵀh=∂t•h，将 (2.5) 精确重排为
\[
\begin{aligned}
&(\partial_t^\bullet h+\tfrac12(\nabla\cdot a)h,\nabla\psi)
+\varsigma^{-1}((1+\chi)h,\nabla\psi)\\
&-(((u-a)\cdot\nabla)m,\nabla\psi)+(w\times m,\nabla\psi)\\
&+((\nabla\cdot a)(\tfrac12h+m-h_a),\nabla\psi)
-(((h+m-h_a)\cdot\nabla)a,\nabla\psi)\\
&-((a\cdot\nabla)h_a,\nabla\psi)
=(\partial_t h_a+\varsigma^{-1}h_a,\nabla\psi).
\end{aligned}\tag{1}
\]
右端使用 Eulerian ∂t ha。外加场的 ALE 输运移到左端，真实时间输入和弛豫均不缩放。

采用稿件平移压力后，将动量、微旋转及 (1) 的磁功逐项相加：
\[
\begin{aligned}
&\mu(((h+m)\cdot\nabla)u,h)-\mu\langle(h_a\cdot n)h,u\rangle_{\partial\Omega}
-\mu(m\times h,w)\\
&-\mu(((u-a)\cdot\nabla)m,h)+\mu(w\times m,h)\\
&+\mu((\nabla\cdot a)(\tfrac12h+m-h_a),h)
-\mu(((h+m-h_a)\cdot\nabla)a,h)
-\mu((a\cdot\nabla)h_a,h).
\end{aligned}\tag{2}
\]
为分析连续约束，仅本节记 C_t(θ)=(h+m−ha,∇θ)。按稿件分相积分及外壁恒等式 (2.20)，式 (2) 等于
\[
\mu\mathcal C_t((u-a)\cdot h).\tag{3}
\]
合法性来自：全局 φ 的切向磁场迹相容，u−a 连续且在界面上法向为零，所以分相足够正则时 (u−a)·h 是全局 H1 函数。静力约束 C=0 才使式 (2) 为零。下面的离散证明不使用这个乘积测试。

## 2. 从原稿耗散推出可分开求解的旋转项

引入标量 s 和 α>0。把动量旋转项写成
\[
2(\nu_r\nabla\times U,\nabla\times v)
-s(\nu_r(\nabla\times u^*+2w^*),\nabla\times v),\tag{4}
\]
把微旋转旋转项写成
\[
8(\nu_rW,z)-2s(\nu_r(\nabla\times u^*+2w^*),z).\tag{5}
\]
星号为已知预测。在连续极限 u*=u、w*=w、s=1 时分别恢复原稿的两项。标量方程须包含
\[
\alpha D_2s+s\|\sqrt{\nu_r}(\nabla\times u^*+2w^*)\|^2
=\text{全部离散磁功}
+(\nu_r(\nabla\times u^*+2w^*),\nabla\times U+2W).\tag{6}
\]
场方程自测试再加 (6) 乘 s 后，旋转贡献严格为
\[
\boxed{\|\sqrt{\nu_r}(\nabla\times U-2W)\|^2
+\|\sqrt{\nu_r}[\nabla\times U+2W-s(\nabla\times u^*+2w^*)]\|^2.}\tag{7}
\]
这由 2|x|²+2|y|²−2sk·(x+y)+s²|k|²=|x−y|²+|x+y−sk|² 得到，取 x=curl U、y=2W。第一个平方就是原稿耗散。

连续层面令 e=s−1。式 (3)、(6) 给出
\[
\alpha e_t+\|\sqrt{\nu_r}(\nabla\times u+2w)\|^2e
=\mu\mathcal C_t((u-a)\cdot h).\tag{8}
\]
联合原磁化方程和乘 s 的 (1)，对 ALE 冻结测试函数 ψ 有
\[
\begin{aligned}
\frac d{dt}\mathcal C_t(\psi)+\varsigma^{-1}\mathcal C_t(\psi)
=-e\big(&-((u-a)\cdot\nabla)m+w\times m\\
&+(\nabla\cdot a)(\tfrac12h+m-h_a)
-((h+m-h_a)\cdot\nabla)a-(a\cdot\nabla)h_a,\nabla\psi\big).
\end{aligned}\tag{9}
\]
这是 e 与 C 的齐次耦合关系。分相足够正则、系数及 ALE 映射有界时，由齐次演化唯一性，e(0)=0、C0=0 推出 e=C=0。因此连续扩展的相容正则分支恢复原模型。此处不声明全局弱解唯一性。

## 3. 预测网格与磁能传递

在共同界面节点标签下预测 X#=2Xn−X(n−1)，通过线性弹性延拓得到已知预测网格 T#。下文所有场方程都在 T# 上求解，系数按预测相划分。实际 X(n+1) 求出后再生成实际网格。两种映射均要求相标签保持、Jacobian J>0、外壁约束满足。

对网格对应 F:s→t，以半密度输入 [J^(−1/2)vs]∘F^(−1) 作目标空间的正交投影。微旋转、磁化权分别为 ζ、1；速度权为 ρ，且目标投影加弱无散约束，是一个速度质量矩阵和压力约束的鞍点问题。

磁势求全局 P2、零均值 φt：
\[
(\nabla\varphi_t,\nabla\psi_t)
=([J^{-1/2}\nabla\varphi_s]\circ F^{-1},\nabla\psi_t)
\quad\forall\psi_t\in S_h^{2,t}\cap L_0^2(\Omega).\tag{10}
\]
测试 φt 并换元得
\[
\|\nabla\varphi_t\|^2
\le\|[J^{-1/2}\nabla\varphi_s]\circ F^{-1}\|^2
=\|\nabla\varphi_s\|^2.\tag{11}
\]
因此四个场均有能量非扩张的线性传递。式 (10) 需要全局 Poisson 型求解；它保持场为梯度，但不自动保持离散静力约束。

每个场在时间层 n 存储 Fn 和已在 Tn 上的前一历史 F−n。二者经同一个输入传递放到 T#，记 F0、F−1。定义
\[
D_2F=(3F-4F_0+F_{-1})/(2\Delta t),\quad
F^*=2F_0-F_{-1},\qquad F=U,W,M,H,\quad H=\nabla\Phi.\tag{12}
\]
H0、H−1 来自 (10)。不能以普通回拉标量势后取梯度替代。

输出时同一个传递分别作用于 F 和 F0，得到 F(n+1) 和 F−(n+1)。这使 2F−F0 整体传递，连接跨网格 G 能量。两个旧层从各自原网格分别独立传递，不足以建立这个结论。

以下 BDF2 步用于 n≥1。初值取原稿相容数据，φ0 由静态磁势问题确定，s0=1、r0=√(γ|Γ0|+C0)。第一步可将全部 D2 一致改为后退 Euler 的 D1，并保持同一磁功、旋转平方和 SAV 配对；该步有自身的一阶能量估计。首步输出和共同传递的初值构成 n=1 的两份历史。下文的 BDF2 G 能量递推从该历史对开始，不将首步的一阶能量与 G 能量混同。

a*取已知预测速度的界面向量 P1 质量投影，再作线性弹性延拓。场方程使用纯反对称相对对流：
\[
b_c^0(u^*,a^*;v,z)=
\tfrac12(c((u^*-a^*)\cdot\nabla)v,z)
-\tfrac12(c((u^*-a^*)\cdot\nabla)z,v).\tag{13}
\]
这是稿件 bc 去掉最后的半散度项。半密度时间项已经承担测度变化，不能重复加入该项。离散能量不要求 a* 的法向等于当前未知 U 的法向。

## 4. 表面 SAV 与向量运动学

记 R#=√(γ|Γ#|+C0)，C0>0。界面向量 P1 空间在接触线满足 Y·n=0。求已知向量曲率：
\[
\langle\boldsymbol\kappa^\#,Y\rangle
=-\langle\nabla_s\mathrm{id},\nabla_sY\rangle.\tag{14}
\]
连续 90° 条件使边界余法向功对允许位移为零；(14) 在离散层面定义允许变分空间中的曲率表示，不声明多面界面逐点满足 90°。

使用同一个界面质量积：
\[
\langle D_2X,Y\rangle=\langle U,Y\rangle,\qquad
D_2r=-\frac{\gamma}{2R^\#}\langle\boldsymbol\kappa^\#,D_2X\rangle
=-\frac{\gamma}{2R^\#}\langle\boldsymbol\kappa^\#,U\rangle.\tag{15}
\]
最后一步取 Y=κ#。因此动量中的 −γr/R#〈κ#,U〉=2rD2r。无需另定义迹算子。X 的 BDF2 使用共同节点标签，接触线位移满足外壁约束。

## 5. 完整线性方程

未知量 (U,Π,W,Φ,M,X,r,s)，其中 H=∇Φ，空间按本稿在 T# 上定义。Π 是直接求解的平移压力。重构物理压力时不再同时要求 p 和 Π 均属不连续 P1。

全部星号场、几何、相系数和 κ# 已知；ha 与 Eulerian ∂t ha 取新时刻数据。所有体积和界面积分在预测网格上。

动量及不可压：
\[
\begin{aligned}
&(\rho D_2U,v)+b_\rho^0(u^*,a^*;U,v)
+2(\nu D(U),D(v))-(\Pi,\nabla\cdot v)\\
&+2(\nu_r\nabla\times U,\nabla\times v)
-s(\nu_r(\nabla\times u^*+2w^*),\nabla\times v)\\
&+s\mu(((h^*+m^*)\cdot\nabla)v,h^*)
-s\mu\langle(h_a\cdot n)h^*,v\rangle_{\partial\Omega}
-\frac{\gamma r}{R^\#}\langle\boldsymbol\kappa^\#,v\rangle=0,\\
&(\nabla\cdot U,q)=0.
\end{aligned}\tag{16}
\]
微旋转：
\[
\begin{aligned}
&(\zeta D_2W,z)+b_\zeta^0(u^*,a^*;W,z)
+2(\eta_sD(W),D(z))+(\eta\nabla\cdot W,\nabla\cdot z)\\
&+8(\nu_rW,z)-2s(\nu_r(\nabla\times u^*+2w^*),z)
-s\mu(m^*\times h^*,z)=0.
\end{aligned}\tag{17}
\]
磁势：
\[
\begin{aligned}
&(D_2H,\nabla\psi)+\varsigma^{-1}((1+\chi)H,\nabla\psi)\\
&-s(((u^*-a^*)\cdot\nabla)m^*,\nabla\psi)
+s(w^*\times m^*,\nabla\psi)\\
&+s((\nabla\cdot a^*)(\tfrac12h^*+m^*-h_a),\nabla\psi)\\
&-s(((h^*+m^*-h_a)\cdot\nabla)a^*,\nabla\psi)
-s((a^*\cdot\nabla)h_a,\nabla\psi)
=(\partial_t h_a+\varsigma^{-1}h_a,\nabla\psi).
\end{aligned}\tag{18}
\]
磁化：
\[
(D_2M,l)+b_1^0(u^*,a^*;M,l)
+\varsigma^{-1}(M-\chi H,l)-(w^*\times M,l)=0.\tag{19}
\]
标量 s：
\[
\begin{aligned}
&\alpha D_2s+s\|\sqrt{\nu_r}(\nabla\times u^*+2w^*)\|^2\\
={}&\mu(((h^*+m^*)\cdot\nabla)U,h^*)
-\mu\langle(h_a\cdot n)h^*,U\rangle_{\partial\Omega}
-\mu(m^*\times h^*,W)\\
&-\mu(((u^*-a^*)\cdot\nabla)m^*,H)+\mu(w^*\times m^*,H)\\
&+\mu((\nabla\cdot a^*)(\tfrac12h^*+m^*-h_a),H)\\
&-\mu(((h^*+m^*-h_a)\cdot\nabla)a^*,H)
-\mu((a^*\cdot\nabla)h_a,H)\\
&+(\nu_r(\nabla\times u^*+2w^*),\nabla\times U+2W).
\end{aligned}\tag{20}
\]
再加 (15)。每个当前场只线性出现。Maxwell 两个磁因子均已知；磁势中的全部非耗散系数已知；磁化旋转保留 w*×M；磁化弛豫保留当前 χH，但磁势不依赖当前 M，所以磁化可最后单独求。

## 6. 能量恒等式和跨网格估计

分别取 v=U、z=W、ψ=μΦ、l=μM/χf，再将 (20) 乘 s。纯反对称对流、压力及 (w*×M,M) 全为零。磁功逐项抵消；表面功等于 2rD2r；旋转项由 (7) 配成两个平方：
\[
\begin{aligned}
&(\rho D_2U,U)+(\zeta D_2W,W)+\frac\mu{\chi_f}(D_2M,M)
+\mu(D_2H,H)+2rD_2r+\alpha sD_2s\\
&+2\|\sqrt\nu D(U)\|^2+2\|\sqrt{\eta_s}D(W)\|^2
+\|\sqrt\eta\,\nabla\cdot W\|^2\\
&+\|\sqrt{\nu_r}(\nabla\times U-2W)\|^2
+\|\sqrt{\nu_r}[\nabla\times U+2W-s(\nabla\times u^*+2w^*)]\|^2\\
&+\frac\mu\varsigma[
\|H\|^2+\|\sqrt\chi H\|^2+\chi_f^{-1}\|M\|^2-\chi_f^{-1}(\chi H,M)]\\
&=\mu(\partial_t h_a+\varsigma^{-1}h_a,H).
\end{aligned}\tag{21}
\]
这一步不使用任何离散乘积测试或离散静力强关系。

对每个能量内积使用
\[
(D_2F,F)=\frac1{4\Delta t}[
\|F\|^2+\|2F-F_0\|^2-\|F_0\|^2-\|2F_0-F_{-1}\|^2
+\|F-2F_0+F_{-1}\|^2].\tag{22}
\]
定义实际网格上的
\[
\begin{aligned}
\mathcal G_u^n&=\tfrac14[\|\sqrt{\rho^n}u^n\|^2+\|\sqrt{\rho^n}(2u^n-u_-^n)\|^2],\\
\mathcal G_w^n&=\tfrac14[\|\sqrt{\zeta^n}w^n\|^2+\|\sqrt{\zeta^n}(2w^n-w_-^n)\|^2],\\
\mathcal G_m^n&=\tfrac\mu{4\chi_f}[\|m^n\|^2+\|2m^n-m_-^n\|^2],\\
\mathcal G_h^n&=\tfrac\mu4[\|h^n\|^2+\|2h^n-h_-^n\|^2],\\
\mathcal G_r^n&=\tfrac12[(r^n)^2+(2r^n-r^{n-1})^2],\\
\mathcal G_s^n&=\tfrac\alpha4[(s^n)^2+(2s^n-s^{n-1})^2],\\
\widetilde E_h^n&=\mathcal G_u^n+\mathcal G_w^n+\mathcal G_m^n
+\mathcal G_h^n+\mathcal G_r^n+\mathcal G_s^n-C_0-\alpha/2.
\end{aligned}\tag{23}
\]
共同历史和传递非扩张性将 (22) 连接到上述实际网格能量。按稿件相同的 Young 不等式，得到
\[
\boxed{\begin{aligned}
&\frac{\widetilde E_h^{n+1}-\widetilde E_h^n}{\Delta t}
+2\|\sqrt\nu D(U)\|^2+2\|\sqrt{\eta_s}D(W)\|^2+\|\sqrt\eta\,\nabla\cdot W\|^2\\
&+\|\sqrt{\nu_r}(\nabla\times U-2W)\|^2
+\|\sqrt{\nu_r}[\nabla\times U+2W-s(\nabla\times u^*+2w^*)]\|^2\\
&+\frac\mu{2\varsigma}\|H\|^2+\frac\mu{2\varsigma}\|\sqrt\chi H\|^2
+\frac\mu{2\chi_f\varsigma}\|M\|^2+\mathcal N_h^{n+1}\\
&\le\frac\mu\varsigma\|h_a\|^2+\mu\varsigma\|\partial_t h_a\|^2 .
\end{aligned}}\tag{24}
\]
其中
\[
\begin{aligned}
\mathcal N_h^{n+1}={}&(4\Delta t)^{-1}\|\sqrt\rho(U-2U_0+U_{-1})\|^2
+(4\Delta t)^{-1}\|\sqrt\zeta(W-2W_0+W_{-1})\|^2\\
&+\mu(4\chi_f\Delta t)^{-1}\|M-2M_0+M_{-1}\|^2
+\mu(4\Delta t)^{-1}\|H-2H_0+H_{-1}\|^2\\
&+(2\Delta t)^{-1}|r-2r^n+r^{n-1}|^2
+\alpha(4\Delta t)^{-1}|s-2s^n+s^{n-1}|^2.
\end{aligned}\tag{25}
\]
投影损失也非负，(24) 已舍去。上述计算不需要时间步小量吸收；仍以预测和输出映射有效为前提，不保证任意步长都不会网格翻转。

## 7. 实际解耦与唯一性

在已知预测网格上，动量矩阵只含 U、Π；微旋转矩阵只含 W；磁势矩阵只含 Φ。分别作线性响应：
\[
U=U^{(0)}+rU^{(r)}+sU^{(s)},\quad
W=W^{(0)}+sW^{(s)},\quad
\Phi=\Phi^{(0)}+s\Phi^{(s)}.
\]
代入 (15)、(20) 后只剩 r、s 的 2×2 线性系统。恢复三个场后单独解 M，再更新 X、生成实际网格并输出。

基本实现需要：同一个 Stokes 型矩阵的三个右端、微旋转矩阵的两个右端、磁势矩阵的两个右端、一个磁化系统和一个 2×2 标量系统。也可先消去 r，形成带已知秩一表面项的速度矩阵。

传递成本另计。两次输入、两次输出磁势传递每步还涉及四个 Poisson 型投影右端；速度传递是带弱无散约束的质量投影。它们不能作为“只加一个标量”而忽略。

固定预测量和历史，考虑齐次差分系统。按 (21) 同样测试，时间项为 3/(2Δt) 倍的各场平方；r、s 有正质量项。弛豫交叉项按 Young 控制，旋转项为两个非负平方。取 ρ>0、ζ>0、μ>0、χf>0、varsigma>0、α>0，得到 U=W=H=r=s=0，然后 M=0，压力由零均值和 inf-sup 唯一。因此预测网格上的完整线性系统及其 2×2 标量 Schur 系统唯一可解。

## 8. 结论边界

- (24) 控制含共同历史及 r、s 的修正能量。离散 r²不必等于实际表面能，s也不必逐步等于1。
- 磁势梯度传递和演化方程不严格保持每一步的静态约束 (H+M−ha,∇ψ)=0。若要求此约束严格成立，需要重新设计联合传递或约束变量，不能向当前系统再原样附加静态方程。
- (8)、(9) 说明相容正则连续分支恢复原模型；未证明全局弱解适定性。
- BDF2 与二阶外推已明确，但预测、投影、共同历史及输出的整体二阶一致性仍需专门论证。能量稳定性不等于二阶收敛。
- 网格有效、相标签保持、同一质量积及相容积分是能量论证的条件。接触线用允许位移空间处理；不宣称离散逐点接触角精确。

本轮给出了完整候选方程、连续约束残差关系、全离散修正能量计算和实际场求解顺序。关键是共同传递磁场梯度历史、逐项配对磁功，并从原速度—微旋转耗散推出可解耦的两个平方。
