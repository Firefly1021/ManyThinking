# 三维空间中曲面的最近点拉回 Whitney 构造

日期：2026-10-27。

## 结论与实际范围

已经具体构造并运行：从三维 Cartesian 四面体背景网格的零水平集切片生成三角曲面，在切片上定义顶点/边/面 Whitney 自由度，再通过最近点映射提升到精确光滑曲面。该构造具有完整的二维曲面复形、稀疏质量与刚度矩阵、CAN 重构、扩散能量关系，以及由闭合离散通量产生的无散对流矩阵。

独立未知量是切片曲面上的系数。原始 Cartesian 节点可通过预计算的局部评价矩阵取得函数值，但没有构造直接作用于原始 Cartesian 节点独立未知量的局部 CAN 演化矩阵。这一表示选择是显式的，不把它包装成已完成原始背景节点 CPM 改进。

理论推导适用于通常假设下的光滑闭定向曲面和合适的曲面剖分/提升。程序运行对象为椭球与环面；未证明网格一致误差定理、任意切片条件数界或相对于经典 CPM 的成本优势。

## 1. 背景切片与精确提升

设 M 为 R3 中的固定光滑闭定向曲面，cp 是其管状邻域中的最近点映射。三维背景网格上的分片线性水平集 phi_h 切出多面体曲面 M_h。四面体中的切片为三角形或四边形；将四边形一致剖分成三角形。

假设 p_h=cp|_{M_h}:M_h->M 是分片光滑的双射，局部导数在切平面上满秩。程序验证生成网格闭合、连通、边共享关系、朝向及各积分点的局部度量正定，但未将这些有限检查称为全局双射证明。

对参考三角形 T_hat，记平面三角形参数化 a_T，定义实际曲面单元映射

\[
\chi_T=cp\circ a_T,\qquad
J_T=D\chi_T=Dcp(a_T)Da_T,\qquad G_T=J_T^TJ_T.
\]

精确曲面上的积分由 sqrt(det G_T) 给出。程序使用7点正权三角形求积，故组装的是几何求积近似内积；以下代数恒等式对所组装矩阵仍成立。

## 2. 零阶、一阶、二阶空间及自由度

在 M_h 上使用最低阶 Whitney 复形

\[
W_h^0\xrightarrow{d}W_h^1\xrightarrow{d}W_h^2.
\]

局部零阶基为参考重心坐标 lambda_i；局部边基为

\[
\widehat\omega_{ij}=\lambda_i d\lambda_j-\lambda_j d\lambda_i;
\]

局部面基为 2 dxi wedge deta，使其在参考三角形上的积分为1。自由度分别为顶点值、有向边积分、有向面积分。

提升空间定义为

\[
S_h^k=(p_h^{-1})^*W_h^k,\qquad k=0,1,2.
\]

因为外微分与拉回可交换，S_h^0 -> S_h^1 -> S_h^2 仍是子复形。用全局定向的顶点、边和面自由度，离散微分矩阵为

\[
B_0\in\mathbb R^{N_e\times N_v},\qquad
B_1\in\mathbb R^{N_f\times N_e},\qquad B_1B_0=0.
\]

B_0 每行只有 -1,+1；B_1 每行有三条边的定向符号。零复合是整数关联结构，与曲面曲率无关。

对足够光滑的形式，使用顶点值、边积分、面积分的规范插值满足可交换关系。完整 Hilbert 空间上有界 cochain 投影的构造和网格一致估计不在本次实现中；不由规范插值直接宣称完整 FEEC 分析已经完成。

## 3. 曲面 Hodge 内积与扩散矩阵

记局部一阶基的参考协变系数为 w_e。单元质量矩阵为

\[
(M_{0,T})_{ij}=\int_{\widehat T}\lambda_i\lambda_j\sqrt{\det G_T},
\]
\[
(M_{1,T})_{ef}=\int_{\widehat T}w_e^TG_T^{-1}w_f\sqrt{\det G_T},
\]
\[
M_{2,T}=\int_{\widehat T}\frac4{\sqrt{\det G_T}}.
\]

边质量矩阵组装时包含全局边定向符号。采用相同的正权求积，M_0、M_1、M_2 为正定质量矩阵。局部点值关系 d lambda_i=sum_e (B_0)_{ei}omega_e 保证

\[
K=B_0^TM_1B_0
\]

与直接组装的梯度刚度矩阵一致，含相同求积误差但保持相同代数结构。

热方程半离散为

\[
M_0\dot c+\varepsilon Kc=0.
\]

有 K*1=0、c^TKc=(B_0c)^TM_1(B_0c)>=0，因此质量守恒、能量耗散。

此处不必在求解时显式构造 M_0^{-1}K；时间离散系统保持稀疏质量/刚度形式。

## 4. CAN 在物理窄带中的表示与局部评价矩阵

对曲面系数 c，定义

\[
u_h(p)=\sum_i c_i\psi_i(p),\qquad
U_h(x)=u_h(cp(x)).
\]

这样 U_h 在每条真实曲面法线上恒定。法向乘积空间的矩阵组织沿用 S_h^k 与一维区间复形的张量积，令

\[
E_h=\mathbf1_s\otimes I_{N_v},\quad D_h=B_s\otimes I_{N_v}.
\]

有 ker D_h=Ran E_h。乘积度量下

\[
M_\Omega=M_s\otimes M_0,
\]
\[
K_\Omega=\varepsilon M_s\otimes K+\gamma K_s\otimes M_0.
\]

故 L_Omega E_h=E_h(-epsilon M_0^{-1}K)，并有 D_h L_Omega=K_defect D_h。程序对真实椭球和环面质量/刚度以及非CAN随机系数核验后一关系。

实际推进只求解 N_v 个系数，不重复求解各法向层。

对背景节点 x_q，可以预计算局部评价行 R_q：先求 p=cp(x_q)，沿 p+t n(p) 与 M_h 相交，找到所在三角形及交点重心坐标 lambda_i，则

\[
U_h(x_q)=\sum_{i\in T_q}\lambda_i c_i=(Rc)_q.
\]

每行最多3项。由于 p_h 的逆通过真实法线与切片相交实现，具有相同 cp 的点使用相同曲面评价。R 是评价映射；c 不经由 R 重设。若每个时间步都需要所有 Cartesian 输出值，每步 Rc 的成本仍需计算。

原型的R构建采用逐查询遍历全部三角形，复杂度约 O(N_query*N_f)，不是已优化的搜索器。实际大规模实现应使用背景单元邻接或空间索引；本次不作成本优越性结论。

## 5. 闭合离散通量产生的无散对流

曲面上设面积形式为 mu，选取离散一阶形式 beta_h，其边积分向量 b 满足

\[
B_1b=0,\qquad \iota_{v_h}\mu=\beta_h.
\]

由于 d beta_h=0，v_h 是分片定义、通量相容的弱无散速度。一个简单选择是 b=B_0 psi；环面还允许闭合而非恰当的通量。本次环面测试使用

\[
\beta_h=d\psi_h+0.2\,I_h^1d\varphi,
\]

其中 varphi 是绕环面主轴的角变量，d varphi 是单值闭合1形式，非全局单值势函数的微分。程序用端点极角的主值差得到边积分，并验证各面闭合及生成树势函数的非恰当性缺陷。该非恰当闭合代表没有经过 Hodge 余闭投影，因此不称为离散调和形式。

在每个参考三角形上，最低阶闭合 Whitney 1形式具有常系数

\[
\widehat\beta_h=b_\xi d\xi+b_\eta d\eta.
\]

由 i_v mu=beta，速度逆变分量是 (b_eta,-b_xi)/sqrt(det G_T)。因此

\[
T_{ij}=\int_M\psi_i v_h\cdot\nabla_M\psi_j\,dS
\]

在单元上化为

\[
(T_T)_{ij}=\frac16
\left(b_\eta\partial_\xi\lambda_j-b_\xi\partial_\eta\lambda_j\right).
\]

度量因子在该通量表达中抵消。由分片无散、边通量相容及曲面闭合，组装后

\[
T+T^T=0,\quad T\mathbf1=0,\quad\mathbf1^TT=0.
\]

代码直接组装 T，不做后验 (T-T^T)/2 修正。

FEEC 中的收缩也已具体落下：组装 C_01=(psi_i,i_v omega_e)，则

\[
T=C_{01}B_0,\qquad I_v^1=M_0^{-1}C_{01}.
\]

transport.py 独立组装并核验此因式分解。没有实现完整各阶 Lie 导数、所有收缩算子或向量形式演化。若将各阶收缩配齐，Cartan 形式 L_v^k=d_h^{k-1}I_v^k+I_v^{k+1}d_h^k 可用于共同组织对流复形；本次数值验证仅覆盖标量对流。

## 6. 对流扩散全离散与实际求解

无散速度下

\[
M_0\dot c+(T+\varepsilon K)c=0.
\]

CN格式为

\[
\left(M_0+\frac\tau2(T+\varepsilon K)\right)c^{n+1}
=\left(M_0-\frac\tau2(T+\varepsilon K)\right)c^n.
\]

直接得到

\[
\frac{\|c^{n+1}\|_{M_0}^2-\|c^n\|_{M_0}^2}{2\tau}
+\varepsilon(B_0c^{n+1/2})^TM_1(B_0c^{n+1/2})=0,
\]

以及 1^T M_0 c^{n+1}=1^T M_0 c^n。CAN 由每个时间层的 U_h=u_h circ cp 保持。

热方程原型使用Jacobi预条件CG；对流扩散使用Jacobi预条件重启GMRES，因为对流矩阵使系统非对称。固定曲面、速度、时间步下矩阵固定，可复用装配及预条件结构。当前Jacobi迭代次数随网格增加，不宣称网格无关求解复杂度。

对于一般非无散给定速度，应保留对应的散度能量项；本次结论针对上面明确构造的无散通量类。

## 7. 程序与核验

prototype.py：NumPy实现Marching Tetrahedra切片、最近点与导数、精确曲面提升求积、M_0/M_1/M_2/B_0/B_1/K、法向张量积恒等式、背景评价、热方程CN与制造解实验。运行生成 verification.json。

transport.py：闭合一阶通量、反对称对流组装、收缩因式分解、GMRES及对流扩散CN核验。运行生成 transport-verification.json。

椭球：x^2/1.1^2+y^2/0.85^2+z^2/0.65^2=1。

环面：(sqrt(x^2+y^2)-0.85)^2+z^2=0.30^2。

背景网格每个立方体按固定主对角线作6个Freudenthal四面体。闭合切片的每条边恰有两个邻面，定向一致，网格连通。椭球Euler示性数2；环面0。

热方程制造解取 u=e^{-t}(z+0.2xy)，f=u_t-epsilon*Delta_M u，epsilon=0.3、T=0.05、dt=0.0025。Delta_M坐标函数由曲面均曲率公式计算，和有限元算子独立。

椭球顶点数804、1590、2594时，L2误差依次为0.0115094530、0.0058141641、0.0033593146。固定时间步，仅作有限网格实验；不把它宣称为空间误差定理。物理曲面使用精确最近点提升，积分采用7点求积，故本实验也不覆盖未知曲面/几何重构误差。

扩散核验的B_1B_0逐面整数缺陷为0；K=B_0^TM_1B_0的相对残差约1e-15；法向约束演化残差低于8e-15。100个实际背景节点及每点3个法向偏移上的重构CAN差异低于6e-13。能量与质量残差受迭代线性求解容差影响。

对流扩散核验使用epsilon=0.03、dt=0.01、随机初值，椭球804顶点、环面1306顶点。T+T^T最大条目约3e-17，收缩因式分解残差约2e-16。CN能量关系相对残差低于6e-13；质量变化低于7e-13。此实验核验结构，不提供对流占优精度、无振荡或保正性结论。

## 8. 理论来源与后续研究位置

- Arnold, Falk, Winther, FEEC: https://arxiv.org/abs/0906.4325 。使用子复形、拉回、Whitney自由度和Hodge内积。
- Holst, Stern, FEEC on hypersurfaces: https://arxiv.org/abs/1005.4455 。几何近似与提升的理论参照，未在本次直接套用全部假设或误差结论。
- Heumann, Hiptmair, Eulerian and semi-Lagrangian methods for convection-diffusion for differential forms: https://www.aimsciences.org/article/doi/10.3934/dcds.2011.29.1471 。对流/收缩的背景参照。
- Boffi, Hu, Liang, Zerbinati, 2026-10-01: https://arxiv.org/abs/2610.01501 。仅核对摘要，研究微分形式对流扩散算子的谱与伪谱；不依据摘要宣称与本方法相同或不同。

当前算法本质上是由背景网格生成的、最近点提升的曲面Whitney有限元，CAN窄带函数由其系数表示。标准FEEC、曲面提升及无散通量工具已有研究基础，未提出新颖性结论。

如果研究目标坚持原始Cartesian节点是独立演化未知量，本构造提供了要保留的结构，但还没有解决该实现问题。若允许拉回系数作为未知量，则当前已经是一套可执行的基础方法，后续应比较几何预处理、评价、稀疏求解和经典CPM重复延拓的总成本，并研究对流主导下的精度与稳定化。
