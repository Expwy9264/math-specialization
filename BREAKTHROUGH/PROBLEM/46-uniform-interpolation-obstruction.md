# M46｜统一单调插值次数不存在的显式一局域反例

## 结论与范围

固定任意有序基点列（包括 M44 的正多边形抛物线点列），都不存在只取决于量子位数 $n$、且适用于全部实系数一局域 Hermitian 输入的有限共同单调插值次数。因而 M44 所提出的“统一次数 $D_n=2^{o(n)}$”路线按原量词不能成立；其实 $D_n$ 只能作为扩展到 $+\infty$ 的上确界理解。

这不改动 M44 的逐输入插值传递定理，也不给出 $s$、$R_n$ 或 $B_n$ 的任何下界。全局次指数问题仍开放。

## 1. 平台合并引理

固定 $X_1<\cdots<X_t$，其中 $t\ge3$。设严格递增的目标点列 $A(\varepsilon)=(a_1(\varepsilon)<\cdots<a_t(\varepsilon))$ 在正斜率输出仿射归一化后收敛到 $A(0)$，并满足
$$
a_1(0)=a_2(0),\qquad a_t(0)>a_1(0).
$$
则 M44 定义的最小严格单调插值次数满足
$$
\delta(X,A(\varepsilon))\longrightarrow+\infty\qquad(\varepsilon\downarrow0).
$$

**证明。** 正斜率输出仿射变换不改变 $\delta$，故可设 $a_1(\varepsilon)=0$、$a_t(\varepsilon)=1$。反设有 $D$ 和一列 $\varepsilon_k\downarrow0$，使存在次数至多 $D$ 的插值多项式 $F_k$，它们在 $I=[X_1,X_t]$ 上严格递增。令 $p_k=F_k'\ge0$，则 $\deg p_k\le D-1$ 且
$$
\int_Ip_k(x)\,dx=1.
$$
在非负性下这就是 $p_k$ 的 $L^1(I)$ 范数。固定有限维多项式空间上的范数等价给出 $p_k$ 的系数一致有界；取子列可使 $p_k\to p$ 按系数收敛，进而在 $I$ 上一致收敛，且 $\deg p\le D-1$、$p\ge0$。但是
$$
0\le\int_{X_1}^{X_2}p(x)\,dx
=\lim_{k\to\infty}\bigl(a_2(\varepsilon_k)-a_1(\varepsilon_k)\bigr)=0.
$$
所以 $p$ 在非退化区间 $[X_1,X_2]$ 上恒为零，多项式恒等定理给出 $p\equiv0$，与 $\int_Ip=1$ 矛盾。证毕。

任意一对固定相邻目标合并、同时首尾增量不趋于零时，同一证明在相应区间上成立。

## 2. 合法的一局域全单谱族

对 $n\ge2$ 定义
$$
M=2^{n-1},\qquad c_i=2^{n-i}\ (2\le i\le n),\qquad
S=\sum_{i=2}^nc_i=M-1,
$$
以及对 $0<\varepsilon<1$ 的 $n$ 量子位 Hermitian 矩阵
$$
\boxed{\quad H_{n,\varepsilon}=MZ_1+\varepsilon\sum_{i=2}^n2^{n-i}Z_i.\quad}
$$
每一项只作用一个量子位，因此这也是合法的至多 5-局域输入。其特征值为
$$
Mz_1+\varepsilon\sum_{i=2}^nc_i z_i,\qquad z\in\{\pm1\}^n.
$$
系数满足 $c_i>\sum_{j>i}c_j$（$2\le i<n$），故不同符号向量给出不同值。又有 $M>S>\varepsilon S$，所以 $z_1=-1$ 的整组 $2^{n-1}$ 个值严格位于 $z_1=+1$ 的整组之下。于是谱恰有 $2^n$ 个单点，且 $0<\varepsilon<1$ 时排序模式不变。

最大、最小特征值为 $\pm(M+\varepsilon S)$。作正斜率输出仿射变换
$$
y\longmapsto\frac{y+M+\varepsilon S}{2(M+\varepsilon S)},
$$
首尾目标变为 $0,1$。第一簇全部落在
$$
\left[0,\frac{\varepsilon S}{M+\varepsilon S}\right],
$$
第二簇全部落在
$$
\left[\frac{M}{M+\varepsilon S},1\right].
$$
当 $\varepsilon\downarrow0$ 时，归一化有序目标趋于两个长度均为 $2^{n-1}$ 的平台 $(0,\ldots,0,1,\ldots,1)$。由平台合并引理，对任意固定的 $2^n$ 点基点列 $X$，
$$
\boxed{\quad \delta\bigl(X,\sigma(H_{n,\varepsilon})\bigr)
\longrightarrow+\infty\qquad(\varepsilon\downarrow0).\quad}
$$

例如 $n=2$ 时 $H_{2,\varepsilon}=2Z_1+\varepsilon Z_2$，归一化谱恰为
$$
\left(0,\ \frac{\varepsilon}{2+\varepsilon},\
\frac{2}{2+\varepsilon},\ 1\right)
\longrightarrow(0,0,1,1).
$$

## 3. 对 M44 剩余假设的精确影响

固定 $n\ge2$ 和任意 $2^n$ 点基点列 $X$，有
$$
\sup_{0<\varepsilon<1}\delta\bigl(X,\sigma(H_{n,\varepsilon})\bigr)=+\infty.
$$
所以即使把输入限制为有理系数、一局域、全单谱且排序稳定，也不存在有限共同次数界。特别地，M44 第 6–7 节用于全局渐近归约的 $D_n$ 不能取成只依赖 $n$ 的有限实数；那里的 $\max_A$ 若保留，只能按扩展上确界理解为 $+\infty$。

M44 的逐输入不等式仍然有效：每个固定的 $(X,A)$ 都有某个有限 $\delta(X,A)$，且可通过该次数给出相应 PSD 阶上界。本文只否定把这个次数进一步统一成 $D_n$，完全没有反向不等式，也没有说明这些矩阵本身需要大 LMI 提升。避免据此声称主问题已有下界答案。
