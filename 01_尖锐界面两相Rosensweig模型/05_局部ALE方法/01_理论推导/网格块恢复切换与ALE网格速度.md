# 网格块恢复切换与 ALE 网格速度

[主稿第 3.2 节](<D:/CelianFile/CelianFile/About FHD Work/A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model/A Fitted ALE Finite Element Method for a Sharp-Interface Two-Phase Rosensweig Model.tex:644>) · [四节点链与成组恢复](./固定连接的局部ALE网格更新.tex#L91) · [局部更新程序](../../06_数值实验/01_全域与局部ALE对照/local.py#L103)

## 一个匀速平移的例子

取原推导中的四节点链 $a-i-j-c$，每条边的权重均为 $b>0$。只写水平分量。外壁顶点 $a$ 固定，界面顶点 $c$ 的位移是 $g(t)=t$。两个体顶点 $i,j$ 构成一个待恢复的块。设 $b<g<3b$，原图上的位移条件始终相容。

由图延拓公式，原图给出

$$
s_i^G=[g-2b]_+,\qquad s_j^G=g-b.
$$

恢复边 $ij$ 的参考向量要求 $s_i=s_j$。令 $ij$ 的权重为零，商图上 $a,c$ 的距离变成 $2b$。当 $g\le 2b$ 时可恢复，且 $s_i=s_j=g-b$。当 $g>2b$ 时，主稿取原图上的位移。合起来得到

$$
s_i(g)=
\begin{cases}
g-b,& b<g\le 2b,\\
g-2b,& 2b<g<3b .
\end{cases}
$$

因此 $s_i(2b)=b$，而 $s_i(2b+)=0$。即使界面光滑运动，体节点位置也会跳变。取 $t_n=2b$ 和 $0<\tau<b$，则

$$
(s_i^{n-1},s_i^n,s_i^{n+1})=(b-\tau,b,\tau),\qquad
\frac{s_i^{n+1}-s_i^n}{\tau}=1-\frac{b}{\tau}.
$$

按主稿第 3.2 节的定义，进入相对输运项的网格速度的水平分量为

$$
\boldsymbol a_h^{*,n+1}(\boldsymbol x_i^{n+1})\cdot\boldsymbol e_1
=\frac{3s_i^{n+1}-4s_i^n+s_i^{n-1}}{2\tau}
=1-\frac{3b}{2\tau}.
$$

固定网格尺度，令 $\tau\to0$，该速度无界。修改恰好等于 $2b$ 处的取值只会改变跳变落在哪个时间步。

## 在二维贴体三角剖分中实现

取 $\Omega=(0,8)^2$，初始磁相为 $(3,5)^2$。用单位正方形的左下至右上对角线剖分，得 128 个三角形。取 $\theta=1/2$，由最小高 $1/\sqrt2$ 得 $b=1/8$。界面整体沿 $\boldsymbol e_1$ 平移，外壁固定。

四个顶点依次为 $(0,4),(1,4),(2,4),(3,4)$。只选取 $\{i,j\}$ 作为非平凡恢复块。每条边的水平投影长度至多为 1，故 $i,j$ 到界面最短路长分别为 $2b,b$。从界面到外壁至少要经过三条边，收缩这条边后至少还需经过两条正权边。四节点链达到这些下界，故上述计算对整个二维图成立。

在这一指定网格、边权和选块下，调用局部更新程序中的位移传播与恢复逻辑，得到下表。最小行列式按各层单元相对于初始参考单元的仿射映射计算。

| $\tau$ | 界面水平速度 | 顶点 $i$ 的 BDF2 水平速度 | 最小行列式 |
|---:|---:|---:|---:|
| $1/32$ | 1 | $-5$ | 0.875 |
| $1/64$ | 1 | $-11$ | 0.875 |
| $1/128$ | 1 | $-23$ | 0.875 |
| $1/256$ | 1 | $-47$ | 0.875 |
| $1/512$ | 1 | $-95$ | 0.875 |
| $1/1024$ | 1 | $-191$ | 0.875 |

## 网格方程提供的控制

以原稿的记号写网格弹性双线性型

$$
B_g(\boldsymbol v,\boldsymbol z)
=2(\mu_g D(\boldsymbol v),D(\boldsymbol z))_\Omega
 +(\lambda_g\nabla\cdot\boldsymbol v,\nabla\cdot\boldsymbol z)_\Omega .
$$

给定第 $n$ 层的界面速度，原稿先求 $\boldsymbol a_h^n\in[S_h^{1,n}]^d$，使其满足

$$
\boldsymbol a_h^n=D_t\boldsymbol X_h^n\ \text{于 }\Gamma_h^n,\qquad
\boldsymbol a_h^n\cdot\boldsymbol n=0\ \text{于 }\partial\Omega.
$$

下式略去时间上标，取 $\boldsymbol Z_h$ 为满足同一组边界数据的任意延拓。网格方程为

$$
B_g(\boldsymbol a_h,\boldsymbol z_h)=0,\qquad
\boldsymbol z_h\in\mathcal A_{h,0}.
$$

其中 $\mathcal A_{h,0}$ 中的函数在界面上为零，在外壁有零法向分量。取 $\boldsymbol z_h=\boldsymbol Z_h-\boldsymbol a_h$ 即得

$$
B_g(\boldsymbol Z_h,\boldsymbol Z_h)
=B_g(\boldsymbol a_h,\boldsymbol a_h)
+B_g(\boldsymbol Z_h-\boldsymbol a_h,\boldsymbol Z_h-\boldsymbol a_h).
$$

因此可用任一允许的延拓控制网格速度的弹性能。在上例中，取 $\boldsymbol Z_h$ 的界面节点值为 $\boldsymbol e_1$，其余节点值为零。在固定空间剖分及 $t_n=2b$ 时，$B_g(\boldsymbol Z_h,\boldsymbol Z_h)$ 与 $\tau$ 无关。

原稿用 $\boldsymbol x_k^{n+1}=\boldsymbol x_k^n+\tau\boldsymbol a_h^n(\boldsymbol x_k^n)$ 推进坐标。若要用这个公式得到上述图延拓的坐标，所需的分片一次速度 $\boldsymbol v_h^n$ 在 $i$ 点的水平分量必须是 $1-b/\tau$。考虑三个参考顶点为 $(0,3),(0,4),(1,4)$ 的三角形。第 $n$ 层的水平边长为 $1+b$，高为 1，故该单元上 $\partial_x v_{h,1}^n=(1-b/\tau)/(1+b)$。仅取这个单元的正应变贡献就有

$$
B_g(\boldsymbol v_h^n,\boldsymbol v_h^n)
\ge \frac{\mu_g}{1+b}\left(1-\frac b\tau\right)^2 .
$$

这与弹性方程给出的上界矛盾。因此这条图更新规则不能与原稿的网格速度方程及坐标推进同时成立。此处比较的是推进坐标的单步速度，前文计算的是对流项中的 BDF2 速度。

在局部子域上求解时，试探函数与比较延拓还需符合该子域的人工边界条件。要得到一致估计，还需控制延拓常数、活动区域的变化以及实际坐标的时间推进。

以上例子表明，逐层单元质量估计不能推出网格速度的一致有界性。主稿第 3.3 节对 $\sqrt J(v\circ\Psi)$ 的时间 Taylor 展开需要单独的轨迹正则性。定理 3.1 中的历史传递等距性和反对称配对仍可逐步成立。该例给定界面运动，只检验网格更新，不能由此判定耦合体方程的收敛阶。
