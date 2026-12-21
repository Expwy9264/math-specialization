# M115｜Order-5 秩一顶点的 32 分量界及一般阶公式

## 0. 结论与量词

令 $E=\{a_1<\cdots<a_t\}$，$t\ge3$，并令
$$P_E=\operatorname{conv}\{(a,a^2):a\in E\}.$$
本文证明以下结论。

**定理 A（order 5）。** 固定 $P_E$ 的任意一支 order-5 实对称 PSD 松弛因子分解
$$\ell_e(v)=\langle U_v,W_e\rangle,\qquad U_v,W_e\in\mathbb S_+^5,$$
其中 $v$ 遍历全部谱顶点、$e$ 遍历全部边。则满足 $\operatorname{rk}U_v=1$ 的顶点数 $t_0$ 满足
$$\boxed{t_0\le32.}$$
这里不要求辅助变量数有统一界，不要求 Slater、连续性、有理系数、对称性、共同对角化或函数的多项式性。

等价地，若共同实函数 SOS 空间的维数满足 $b(E)\le5$，则 $t\le32$；换言之
$$\boxed{t\ge33\quad\Longrightarrow\quad b(E)\ge6.}$$
任意多边形在 order 5 的既有一般秩一计数为 $C(5,1)=121$；这里使用抛物线结构得到更强的 $32$。该结论只数秩一**顶点**因子，不对偶到 facet 因子，也不排除高阶顶点因子。

事实上证明给出一个一般阶公式。对 $m\ge2$，令 $Y_m\subset\mathbb{CP}^m$ 是任一非奇异复四次超曲面，记其总 Betti 数为 $\mathcal B_m$。则任意 order-$s$（$s\ge3$）分解的秩一顶点数至多为
$$\boxed{N_s:=\frac12\mathcal B_{s-1}.}$$
显式地，写
$$\chi_m=4\sum_{j=0}^{m-1}(-4)^{m-1-j}\binom{m+1}{j},$$
则
$$\mathcal B_m=\begin{cases}
\chi_m,&m\text{ 为奇数},\\
2m-\chi_m,&m\text{ 为偶数}.
\end{cases}$$
因此 $N_3=4$、$N_4=12$、$N_5=32$。M110 的 order-4 界 $10$ 比本文的一般公式更强，本文不替代它；本文的新结论是 order-5 的 $32$ 及统一扰动机制。

本结果不改变 $R_n$ 或 $B_n$ 的区间，也不渐近优于 M15 或 M4。

## 1. 二次底轨迹上非负四次型的统一光滑化

以下引理不假定底轨迹不可约、约化、等维或光滑。

**引理 B（四次超曲面计费）。** 设 $m\ge2$，$q_1,\ldots,q_r$ 是 $\mathbb R^{m+1}$ 上的实二次型，令
$$X=\{[z]\in\mathbb{RP}^m:q_1(z)=\cdots=q_r(z)=0\}.$$
设 $F$ 是实四次齐次型，并在 $X$ 上处处非负。令 $Z=X\cap\{F=0\}$。则
$$2b_0(Z)\le\mathcal B_m,$$
其中 $b_0$ 是通常连通分量数（实代数集上也等于半代数连通分量数）。

**证明。** 若 $Z=\varnothing$ 则显然。设其连通分量为 $C_1,\ldots,C_N$。实代数集可三角剖分且局部可缩，故分量数有限，并可为每个 $C_i$ 选取两两不交、连通的开邻域 $U_i$，使其边界满足 $\partial U_i\cap Z=\varnothing$。若 $C_i$ 同时是 $X$ 的一整个连通分量，还可要求 $\partial U_i\cap X=\varnothing$：此时 $C_i$ 与其余 $X$ 有不交邻域。取一点 $p_i\in C_i$。

令
$$Q=\sum_{j=1}^r q_j^2,\qquad G=\Bigl(\sum_{k=0}^m z_k^2\Bigr)^2.$$
于是 $Q$ 是四次型，$Q=0$ 的实射影轨迹恰为 $X$，且 $G>0$ 于 $\mathbb{RP}^m$ 的每一点。若 $r=0$，则 $Q=0$、$X=\mathbb{RP}^m$，下述论证仍成立。

固定 $i$，我们断言：充分小的 $c>0$ 使
$$H_c:=Q+cF>0\qquad\text{在 }\partial U_i\text{ 上}.$$
令 $B_i=\partial U_i\cap X$。若 $B_i$ 非空，则 $C_i$ 不是 $X$ 的整个分量（由邻域的第一种构造），而 $\partial U_i\cap Z=\varnothing$ 给出 $F>0$ 于 $B_i$。故存在 $\partial U_i$ 中包含 $B_i$ 的开集 $N_i$ 使 $F>0$ 于 $N_i$；$B_i=\varnothing$ 时取 $N_i=\varnothing$。在 $N_i$ 上，对任意 $c>0$ 都有 $Q+cF>0$。在紧集 $\partial U_i\setminus N_i$ 上有 $Q>0$，而 $F$ 有界，故充分小的 $c>0$ 使 $Q+cF>0$。对有限个 $i$ 取共同的小 $c>0$。

在 $C_i$ 上有 $H_c=0$。再取充分小的 $\varepsilon>0$，使
$$K:=H_c-\varepsilon G>0\quad\text{于每个 }\partial U_i,
\qquad K(p_i)<0\quad\text{对每个 }i.$$
非奇异复四次超曲面在实四次型系数空间中稠密：其判别式不恒为零（例如 Fermat 四次型），故非零实判别式的零点集不能含有实开集。于是可取任意接近 $K$ 的实四次型 $\widetilde K$，其复零轨迹非奇异，并保持在每个 $p_i$ 为负、在每个 $\partial U_i$ 上为正。

在 $U_i$ 内取从 $p_i$ 到 $\partial U_i$ 的一条路径，介值性给出 $\widetilde K=0$ 的点。该点所在实零分量不能穿过 $\partial U_i$，故整个分量位于 $U_i$。不同 $U_i$ 给出不同分量，所以 $\widetilde K(\mathbb R)$ 至少有 $N$ 个分量。

Smith 不等式（实系数齐次方程的复轨迹与共轭不动点轨迹）给
$$b(\widetilde K(\mathbb R);\mathbb Z_2)
\le b(\widetilde K(\mathbb C);\mathbb Z_2)=\mathcal B_m.$$
另一方面，$\widetilde K(\mathbb R)$ 的每个分量都是正的维数 $m-1$ 的闭连通流形；其 $\mathbb Z_2$ 系数 $0$ 维及最高维 Betti 数均为 $1$（最高维使用模二基本类，无需可定向性）。故每个分量的总 $\mathbb Z_2$ Betti 数至少为 $2$。于是 $2N\le\mathcal B_m$，即 $b_0(Z)\le\mathcal B_m/2$。$\square$

**注。** 这里不是把原奇异底轨迹光滑化，也不是对原零集直接套光滑超曲面公式。关键的局部符号是：在边界与 $X$ 相遇处 $F>0$，在边界其余部分 $Q>0$；小参数 $c$ 把两种正性合成在同一个四次型中。

## 2. 四次超曲面的 Betti 数

设 $Y=Y_m\subset\mathbb{CP}^m$ 是非奇异四次超曲面，$h$ 是超平面类。由法丛公式，
$$c(TY)=\frac{(1+h)^{m+1}}{1+4h}\Big|_Y,\qquad \int_Yh^{m-1}=4.$$
故 Euler 特征为
$$\chi_m=4[h^{m-1}]\frac{(1+h)^{m+1}}{1+4h}
=4\sum_{j=0}^{m-1}(-4)^{m-1-j}\binom{m+1}{j}.$$
由 Lefschetz 超平面定理和 Poincaré 对偶，除中间维数外，$Y$ 的各维 Betti 数与 $\mathbb{CP}^{m-1}$ 相同。

* 若 $m$ 为奇数，则复维数 $m-1$ 为偶数，总 Betti 数 $\mathcal B_m=\chi_m$。
* 若 $m$ 为偶数，则复维数 $m-1$ 为奇数；中间 Betti 数为 $m-\chi_m$，故 $\mathcal B_m=2m-\chi_m$。

特别地，$m=4$ 时
$$c_3(TY)=(10-40+80-64)h^3=-14h^3,\qquad \chi_4=-56.$$
于是
$$b_0=b_2=b_4=b_6=1,\qquad b_1=b_5=0,\qquad b_3=4-\chi_4=60,$$
所以 $\mathcal B_4=64$，引理 B 给出 $b_0(Z)\le32$。

## 3. 从引理 B 到秩一谱顶点

该归约与 M110 §1 相同，这里写出全部量词。令 $\mathcal U$ 为全部顶点因子的张成，$\mathcal W_0\subseteq\mathcal U$ 为其中秩一因子的张成，记这些顶点数为 $t_0$。M40 的锥表示使 $\mathcal U\cap\mathbb S_+^s$ 线性投到 $P_E$ 的齐次锥；因而 $\mathcal W_0\cap\mathbb S_+^s$ 中每个 PSD 元的像仍在该锥内。

在公共有效支撑上取 $H\succ0$，并令
$$X_W=\{[z]\in\mathbb{RP}^{s-1}:zz^T\in W_{0,\mathbb R}\}.$$
它是若干个实二次型的公共零轨迹。输出可写为
$$\Phi([z])=\left(\frac{D_1(z)}{D_0(z)},\frac{D_2(z)}{D_0(z)}\right),
\qquad D_0(z)=z^THz>0,$$
其中 $D_0,D_1,D_2$ 为实二次型，且 $\Phi(X_W)\subseteq P_E$。定义四次型
$$F=D_0D_2-D_1^2.$$
由 $P_E\subset\{y\ge x^2\}$，$F\ge0$ 于 $X_W$。在 $Z=X_W\cap\{F=0\}$ 上，$\Phi$ 的像属于
$$P_E\cap\{(x,x^2):x\in\mathbb R\}=\{(a,a^2):a\in E\},$$
是有限集。连续性迫使 $\Phi$ 在 $Z$ 的每个连通分量上为常数。每个秩一顶点因子 $U_v=z_vz_v^T$ 给出 $[z_v]\in Z$，不同秩一谱顶点给出不同的有限像，故 $t_0\le b_0(Z)$。对 $m=s-1$ 应用引理 B 得 $t_0\le N_s$，order 5 得 $t_0\le32$。$\square$

若 $b(E)\le s$，共同函数空间的 Gram 表示给出 order-$s$ 且全部顶点因子秩一的分解，所以 $t=t_0\le N_s$；取 $s=5$ 即得第 0 节的第二结论。

## 4. 精度、非推论及与既有结果的关系

1. 本证明覆盖底轨迹奇异、非约化、非等维、含非实复组件以及原零集具有正维或孤立实分量的情况；不使用 Bézout 点数代替连通分量计数。
2. $32$ 是严格证明的统一上界，不声称可达或最优。M110 的 order-4 界 $10$ 优于本文一般公式的 $12$。
3. 定理不排除 order-5 分解中存在秩二及以上顶点因子，不给出任意 order-5 提升的统一 $t$ 界，也不能对偶化用于秩一 facet 因子。
4. 对一般 order-$s$，$\mathcal B_{s-1}$ 最终增长很快，本文不声称渐近改进 M4 的 $\log_2t\le s(s+1)/2$ 或 M15 的构造。
5. 对主问题，只新增阈值 $t\ge33\Rightarrow b(E)\ge6$ 和 order-5 固定分解的秩一顶点界；$R_n,B_n$ 均不变。

## 5. 可运行核验与文献接口

`verify-order5-rank-one.py` 用 SymPy 精确展开 Chern 类公式，核验 $m=2,\ldots,8$ 的 $\chi_m,\mathcal B_m,N_{m+1}$，特别核验
$$\chi_2=-4,\quad\chi_3=24,\quad\chi_4=-56,\quad
\mathcal B_2=8,\quad\mathcal B_3=24,\quad\mathcal B_4=64,$$
以及 $N_3=4,N_4=12,N_5=32$ 和 $C(5,1)=121$。脚本只核验显式算术，不代替引理 B、Smith 不等式或 Lefschetz 定理。

Smith 不等式的精确实射影形式可参见 Barone–Basu, *Refined bounds on the number of connected components of sign conditions on a variety*, Theorem 2.5：
<https://www.math.purdue.edu/~sbasu/refined_bounds-04-21-11.pdf>
其陈述为同一实齐次方程族的复射影零集总 $\mathbb Z_2$ Betti 数，上界其实射影零集的总 $\mathbb Z_2$ Betti 数。本文另外只使用标准实代数三角剖分、四次判别式稠密性、Chern 类、Lefschetz 超平面定理和模二基本类；上述推导给出了各自所需的全部专门量词。
