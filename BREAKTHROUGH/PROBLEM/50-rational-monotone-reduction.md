# M50｜区间无极点有理单调插值的 PSD 阶归约

## 结论与范围

沿用 M44 的有序基点列 $X=(x_1<\cdots<x_t)$、区间 $[L,R]$ 以及下边和凹上边松弛函数 $q_j$。设 $F=f/g$ 在 $[L,R]$ 上分母无零点且严格单调，记
$$
r=\max\{\deg f,\deg g\}.
$$
若 $X$ 的全部边具有阶 $d$ 的任意实对称 PSD 因子分解，则像点集 $F(X)$ 有阶至多
$$
\boxed{d^3(2r-1)}
$$
的实对称 PSD 因子分解。若 $D=r-1$ 为奇数，同一构造可缩短为 $d^3(2D-1)=d^3(2r-3)$。$g=1$ 时恢复 M44。

这是逐输入精确归约，不是统一低双次数存在性定理。M51 将给出一局域谱使正多边形底座上的最小双次数为指数量级，因此本归约仍未解决 $R_n,B_n$。

## 1. 清分母差商与全边恒等式

给 $f,g$ 同乘 $-1$（如有必要），设 $g>0$ 于 $[L,R]$。令 $\varepsilon=1$ 或 $-1$ 分别对应递增、递减。对 $c\in X$ 定义
$$
K_c(x)=\varepsilon\frac{F(x)-F(c)}{x-c}
$$
并在 $x=c$ 连续延拓。严格单调给 $K_c\ge0$。多项式
$$
N_c(x)=\varepsilon\bigl(f(x)g(c)-f(c)g(x)\bigr)
$$
在 $x=c$ 为零且次数至多 $r$，故可写 $N_c(x)=(x-c)H_c(x)$，其中
$$
\deg H_c\le r-1=:D,\qquad
K_c(x)=\frac{H_c(x)}{g(x)g(c)}.
$$
分母为正，所以 $H_c$ 是整个 $[L,R]$ 上的**非负多项式**，可以逐字使用 M44 的 Markov–Lukács 固定权展开。

对相邻点 $a=x_j,b=x_{j+1}$，目标下边在 $z=F(x)$ 处满足
$$
Q_j(F(x))=(F(x)-F(a))(F(x)-F(b))
=q_j(x)K_a(x)K_b(x).
$$
首尾凹上边把 $(j,a,b)$ 换为 $(t,L,R)$ 后完全相同；递减只交换目标端点次序。于是
$$
\boxed{\quad g(x)^2g(a)g(b)\,Q_j(F(x))
=q_j(x)H_a(x)H_b(x).\quad}\tag{1}
$$
这里没有使用 Jensen，也没有把凹上边误当下边。

## 2. 张量构造与正行列缩放

按 M44 对 $H_aH_b$ 作偶奇次 Markov–Lukács 展开，固定权为
$$
1,\quad x-L,\quad R-x,\quad (x-L)(R-x).
$$
这些权均在原底座上有阶 $d$ 的 PSD 证书 $Z_\alpha$。每个一般项形如
$$
q_j(x)\omega_\alpha(x)\omega_\beta(x)p(x)^2,
\qquad \deg p\le D.
$$
取矩向量 $v(x)=(1,x,\ldots,x^{2D})$ 和 $M_x=v(x)v(x)^T$。令
$$
\widetilde U_x=U_x\otimes U_x\otimes U_x\otimes M_x,
$$
并对相应系数向量外积 $Y_p$ 取
$$
\widetilde W_{j;\alpha,\beta}
=W_j\otimes Z_\alpha\otimes Z_\beta\otimes Y_p.
$$
对所有有限项求和得到 PSD 的 $\widetilde W_j$，满足
$$
\langle\widetilde U_x,\widetilde W_j\rangle
=q_j(x)H_a(x)H_b(x).
$$
矩阵阶为 $d^3(2D+1)=d^3(2r-1)$；$D$ 为奇数时所有平方因子次数至多 $D-1$，故可改用长度 $2D-1$ 的矩向量。

最后定义正标量缩放
$$
\widehat U_x=g(x)^{-2}\widetilde U_x,\qquad
\widehat W_j=g(a)^{-1}g(b)^{-1}\widetilde W_j.
$$
两边 PSD 性不变，式 (1) 给出 $\langle\widehat U_x,\widehat W_j\rangle=Q_j(F(x))$。上边同理。故定理得证，且没有近似、删点、秩或对角块限制。

## 3. 有理复杂度判据及实代数判定

定义 $\rho(X,A)$ 为满足上述条件的最小 $r\ge1$。取 $g=1$ 及 M44 的多项式存在性可知 $\rho<\infty$ 且 $\rho\le\delta$。特别有正多边形底座时
$$
s(A)\le C(\log(t+1))^3(2\rho(\mathcal R_t,A)-1).
$$

固定 $r$，以 $2r+2$ 个分子分母系数为未知量，插值等价于线性方程
$$
f(x_i)=a_i g(x_i).
$$
无零分母可统一为 $g>0$ 于 $[L,R]$。记 $P=f'g-fg'$；在目标已严格递增时，严格单调递增等价于 $P\ge0$ 于全区间。事实上，非负而非恒零的 $P$ 只有有限个零点，不能在任一子区间恒零，故积分为正；严格递减用 $P\le0$。所以 $\rho\le r$ 是一阶实闭域公式，逐次增加 $r$ 可作精确但无时限上界的符号判定。$P$ 对未知 $(f,g)$ 是双线性，不能未经处理把联合问题称为普通 SDP。

另有一个维数下界。若 $\mathbb K_0=\mathbb Q(X)$，给定一组插值的全部系数生成域 $\mathbb K$，则 $a_i=f(x_i)/g(x_i)\in\mathbb K_0\mathbb K$，故
$$
\operatorname{trdeg}_{\mathbb Q}\mathbb Q(A)
\le\operatorname{trdeg}_{\mathbb Q}\mathbb Q(X)+2r+2.
$$
固定代数底座时右边仅为 $2r+2$。对 5-局域输入只能代入其真实谱域超越度，不能误用任意 $t$ 个独立目标的下界。

## 4. 三点平台模型：有理与多项式的差别

任取 $x_0<x_1<x_2$ 和 $a_0<a_1<a_2$，置
$$
u(x)=\frac{(x_2-x_1)(x-x_0)}{(x_1-x_0)(x_2-x)},
\qquad \kappa=\frac{a_2-a_1}{a_1-a_0}>0,
$$
$$
F(x)=\frac{a_2u(x)+\kappa a_0}{u(x)+\kappa}.
$$
在 $x_2$ 取连续极限 $a_2$。复合后仍是双次数 $1$ 的 Möbius 函数，且
$$
u'(x)=\frac{(x_2-x_1)(x_2-x_0)}{(x_1-x_0)(x_2-x)^2}>0,
$$
$$
\frac{d}{du}F=\frac{\kappa(a_2-a_0)}{(u+\kappa)^2}>0.
$$
在 $[x_0,x_2)$ 上 $u\ge0$，故分母 $u+\kappa\ge\kappa>0$；极点不在闭区间。

因此三点 $(0,\varepsilon,1+\varepsilon)$ 的多项式次数可随 $\varepsilon\downarrow0$ 无界，而 $\rho=1$。这只是说明 M46 的多项式紧性障碍不直接适用于有理函数；极点在极限中趋近区间，并不提供一般 $t$ 点的低双次数构造。M51 将给出另一类二阶曲率障碍，无法靠区间外移动极点来规避。
