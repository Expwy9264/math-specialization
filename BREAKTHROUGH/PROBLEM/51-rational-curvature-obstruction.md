# M51｜二阶差商交替给出一局域谱的指数有理插值下界

## 结论与范围

M50 的有理函数可以绕过 M46 的平台紧性障碍，但不能绕过曲率振荡计数。对 M49 的同一固定正切正多边形底座及强二进一局域谱，任意区间无极点的单调有理插值的双次数至少为 $2^n/18+O(1)$，而 M27 仍给 $O(n^2)$ 的 PSD 提升。

所以 M50 所需的“统一 $2^{o(n)}$ 有理双次数”同样为假。这依然不是一般 LMI 下界，更不决定 $R_n,B_n$。

## 1. 二阶差商符号变化的零点引理

给定 $x_1<\cdots<x_t$ 和 $F\in C^2$，记二阶差商
$$
D_i=F[x_i,x_{i+1},x_{i+2}]
=\frac{(F(x_{i+2})-F(x_{i+1}))/(x_{i+2}-x_{i+1})
-(F(x_{i+1})-F(x_i))/(x_{i+1}-x_i)}{x_{i+2}-x_i}.
$$
广义均值定理给 $\xi_i\in(x_i,x_{i+2})$ 使 $D_i=F''(\xi_i)/2$。

**引理。** 列出全部非零 $D_i$，若其符号有 $V$ 次相邻变化，则 $F''$ 至少有 $\lceil V/3\rceil$ 个不同零点。

**证明。** 将非零下标列为 $i_1<\cdots<i_m$。每次符号变化 $\ell$ 在两点 $\xi_{i_\ell},\xi_{i_{\ell+1}}$ 上给 $F''$ 异号，故零点位于
$$
J_\ell=(x_{i_\ell},\,x_{i_{\ell+1}+2}).
$$
依次取第 $1,4,7,\ldots$ 次变化。对这样相邻两次选取 $\ell$ 与 $\ell+3$，有
$$
i_{\ell+3}\ge i_{\ell+1}+2,
$$
故后一个 $J_{\ell+3}$ 的左端不早于前一个 $J_\ell$ 的右端；这些开区间两两不交。每个区间至少含一个零点，得到 $\lceil V/3\rceil$ 个不同零点。证毕。

若 $F=f/g$，$r=\max\{\deg f,\deg g\}$ 且 $g$ 在区间无零点，令
$$
P=f'g-fg',\qquad S=P'g-2Pg'.
$$
则
$$
F'=\frac P{g^2},\qquad F''=\frac S{g^3},\qquad \deg S\le3r-3.
$$
若 $V>0$，$S$ 不恒为零，所以其不同零点至多 $3r-3$ 个。引理遂有
$$
\boxed{\quad 3r-3\ge\left\lceil V/3\right\rceil\ge V/3,
\qquad r\ge1+V/9.\quad}\tag{1}
$$

## 2. 强二进谱的交替割线

取整数一局域 Hermitian 矩阵
$$
H_n=\sum_{i=0}^{n-1}6^i\frac{I-Z_i}{2},\qquad n\ge3,
$$
其谱为子集和 $\{\sum_i6^ib_i:b_i\in\{0,1\}\}$，共 $N=2^n$ 点。因 $6^j>\sum_{i<j}6^i$，排序与普通二进整数序一致。第 $r$ 个相邻谱隙为
$$
G_r=d_k,\qquad d_k=6^k-\sum_{i<k}6^i,
$$
其中 $k$ 是 $r$ 的二进末尾连续 $1$ 的个数。特别 $d_0=1$、$d_1=5$ 且 $d_k\ge5$（$k\ge1$）。所以
$$
G_r=1\quad(r\text{ 偶}),\qquad G_r\ge5\quad(r\text{ 奇}).\tag{2}
$$

沿用 M49 的合法正多边形节点
$$
X_j=\tan\theta_j,\qquad
\theta_j=\frac{(j-(N-1)/2)\pi}{N},\qquad \Delta=\frac\pi N.
$$
只保留 $|\theta_j|\le\pi/4$ 的中央节点。对 $N\ge4$，它们恰为 $N/4\le j\le3N/4-1$，共 $N/2$ 个。由正切均值定理，每个中央节点间距
$$
h_j=X_{j+1}-X_j=\Delta\sec^2\xi\in[\Delta,2\Delta].\tag{3}
$$

设 $m_j=G_j/h_j$。若 $i$ 为偶数，(2)--(3) 给
$$
m_i\le\frac1\Delta<\frac5{2\Delta}\le m_{i+1}.
$$
若 $i$ 为奇数，则不等号反向。因此对所有完整落在中央节点中的三元组，即
$$
N/4\le i\le3N/4-3,
$$
二阶差商 $D_i=(m_{i+1}-m_i)/(X_{i+2}-X_i)$ 的符号严格按 $+,-,+,-,\ldots$ 交替。共有 $N/2-2$ 个差商及
$$
V=N/2-3\ge1\qquad(n\ge3)
$$
次符号变化。

## 3. 指数双次数与多项式提升并存

将 $V=N/2-3$ 代入 (1)，任何允许有理插值均满足
$$
\boxed{\quad r\ge1+\frac{N/2-3}{9}
=\frac N{18}+\frac23>\frac{2^n}{18}.\quad}
$$
故最小双次数 $\rho(\mathcal R_N^{\tan},\sigma(H_n))>2^n/18$，绝不可能是统一 $2^{o(n)}$。

另一方面，M27 对权 $c_i=6^i$ 的条件直接成立：$c_1=6>c_0=1$，而 $j\ge2$ 时
$$
c_0+2\sum_{1\le i<j}c_i
=1+2\frac{6^j-6}{5}<6^j=c_j.
$$
故同一谱有
$$
\boxed{\quad s(\sigma(H_n))\le1+n+\binom n2=O(n^2).\quad}
$$
这再次证明小 LMI 与巨大插值复杂度可以并存。它只否定把 M50 的统一双次数归约当成全局次指数证明，不改变一般实对称 LMI 的原问题。
