# M54｜POVM 最大项与平方保真度下界证书的秩封顶

## 结论与范围

Lee–Wei–de Wolf 的最大项和平方保真度 POVM 下界，经允许的正行缩放及列归一化后，仍分别受普通秩和秩平方控制。二阶谱矩多边形的松弛矩阵普通秩至多 $3$，所以两种证书分别至多 $3$ 和 $9$，不能产生随 $n$ 增长的下界。

这不是 PSD 秩上界，也不限制任意实对称 PSD 因子或辅助变量；它只是排除两类下界证书。原文定义见 [Lee–Wei–de Wolf, arXiv:1407.4308v1](https://arxiv.org/pdf/1407.4308v1)，Definitions 18、20、23、25 及 Theorems 19、24。

## 1. 最大项证书至多普通秩

设非负矩阵 $P\in\mathbb R_+^{m\times n}$ 为列随机矩阵，并令
$$
B_4(P)=\sum_{i=1}^m\max_{1\le j\le n}P_{ij}.
$$
取每行最大化列 $j(i)$，构造 $m\times m$ 矩阵
$$
Q_{k,i}=P_{k,j(i)}.
$$
其列均选自 $P$，所以仍为列随机且 $\operatorname{rank}Q\le\operatorname{rank}P$，而
$$
\operatorname{Tr}Q=\sum_iP_{i,j(i)}=B_4(P).
$$
列随机矩阵的 $\ell^1$ 算子范数为 $1$，故每个复特征值模长至多 $1$；非零特征值按重数恰有 $\operatorname{rank}Q$ 个。于是
$$
\boxed{\quad B_4(P)=\operatorname{Tr}Q
\le\sum_{\lambda\in\sigma(Q)}|\lambda|
\le\operatorname{rank}Q\le\operatorname{rank}P.\quad}
$$
正行缩放再归一化列不增加普通秩，因此同一结论覆盖缩放版本 $B_4'$。

## 2. 第一项保真度比较

对任意列随机 $Q$ 定义
$$
C(Q)=\left(\min_{q\in\Delta}q^TF(Q)q\right)^{-1},
\qquad F(Q)_{jk}=\sum_a\sqrt{Q_{aj}Q_{ak}}.
$$
令 $m_a=\max_jQ_{aj}$，只保留 $m_a>0$ 的行，并写 $Q_{aj}=m_ax_{aj}$，其中 $0\le x_{aj}\le1$。对任意 $q\in\Delta$，
$$
\begin{aligned}
q^TF(Q)q
&\ge\sum_{a,j}q_j^2Q_{aj}
=\sum_a m_a\sum_jq_j^2x_{aj}\\
&\ge\sum_a m_a\sum_jq_j^2x_{aj}^2
\ge\sum_a m_a\left(\sum_jq_jx_{aj}\right)^2
=\sum_a\frac{(Qq)_a^2}{m_a}.
\end{aligned}
$$
加权 Cauchy–Schwarz 给
$$
\sum_a\frac{(Qq)_a^2}{m_a}\ge\frac1{\sum_am_a}=\frac1{B_4(Q)},
$$
所以 $C(Q)\le B_4(Q)\le\operatorname{rank}Q$。

## 3. 对角张量平方与平方保真度

设 $r=\operatorname{rank}P$，作 $m^2\times n$ 列随机矩阵
$$
\widetilde P_{(a,b),j}=P_{aj}P_{bj}.
$$
若 $P$ 有秩 $r$ 分解，则各列外积矩阵 $p_jp_j^T$ 落在 $r^2$ 维乘积空间中，故 $\operatorname{rank}\widetilde P\le r^2$。并且
$$
F(\widetilde P)_{jk}
=\sum_{a,b}\sqrt{P_{aj}P_{ak}P_{bj}P_{bk}}
=F(P)_{jk}^2.
$$
由 Theorem 19 的 $B_3$ 定义，恰有 $B_3(P)=C(\widetilde P)$，从而
$$
\boxed{\quad B_3(P)=C(\widetilde P)
\le B_4(\widetilde P)
\le\operatorname{rank}\widetilde P\le r^2.\quad}
$$
同样对正行缩放和列归一化取极值，普通秩界不变，故 $B_3'(P)\le r^2$。

二阶谱矩多边形每一边松弛都是 $1,x,x^2$ 的仿射式在顶点上的取值，松弛矩阵普通秩至多 $3$。因此
$$
\boxed{\quad B_4'(S(a))\le3,\qquad B_3'(S(a))\le9.\quad}
$$
这些常数只封顶相应下界泛函，不能被反向读成 $s(E)\le3$ 或 $s(E)\le9$。
