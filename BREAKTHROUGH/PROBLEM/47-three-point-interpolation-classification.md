# M47｜三节点单调插值的精确矩分类与逐间隙次数证书

## 范围

本文只精确处理 M44 的单调插值问题本身，不处理一般 PSD 提升尺寸，也不推出 $R_n,B_n$ 下界。统一次数不存在已经由 M46 的一局域谱反例证明；这里补充三节点的可计算分类和适用于任意点列的逐间隙定量证书。

## 1. 三节点的精确非负矩公式

经输入、输出仿射归一化，只需考虑
$$
X=(0,u,1),\qquad A=(0,b,1),\qquad 0<u,b<1.
$$
对整数 $r\ge0$，令 $\Pi_r^+$ 为次数至多 $r$、在 $[0,1]$ 上非负的实多项式，定义
$$
\lambda_r(u):=\min_{p\in\Pi_r^+\setminus\{0\}}
\frac{\int_0^u p(x)\,dx}{\int_0^1p(x)\,dx}.
$$
归一化分母为 $1$ 后，有限维范数等价给出系数紧性，所以最小值存在，并且 $\lambda_{r+1}(u)\le\lambda_r(u)$。

**定理 1.** 最小严格递增插值次数精确满足
$$
\boxed{\quad
\delta((0,u,1),(0,b,1))
=1+\min\{r\ge0:\lambda_r(u)\le b\le1-\lambda_r(1-u)\}.\quad}
$$

**证明。** 次数至多 $d=r+1$ 的允许插值恰为 $F(x)=\int_0^xp(y)\,dy$，其中 $p\in\Pi_r^+$ 的总积分为 $1$、在 $[0,u]$ 上积分为 $b$；非零非负多项式不可能在子区间恒零，所以积分确实严格递增。必要性由 $\lambda_r$ 的定义及对 $p(1-x)$ 的反射而得。

反之，若 $b<u$ 且 $\lambda_r(u)\le b$，取总积分为 $1$ 的极小元 $p_*$，其左质量为 $\lambda=\lambda_r(u)$。令
$$
p_\mu=(1-\mu)+\mu p_*,\qquad
\mu=\frac{u-b}{u-\lambda}\in[0,1].
$$
则 $p_\mu\in\Pi_r^+$，总积分为 $1$，左质量恰为 $b$。$b=u$ 用常数密度，$b>u$ 对 $x\mapsto1-x$ 反射后归结到前一种情形。证毕。

## 2. 精确实 SDP 表示

Markov–Lukács 在 $[0,1]$ 上的精确表示为
$$
\begin{aligned}
r=2k:&\quad p=q^2+x(1-x)s^2,
&&\deg q\le k,\ \deg s\le k-1,\\
r=2k+1:&\quad p=xq^2+(1-x)s^2,
&&\deg q,\deg s\le k.
\end{aligned}
$$
把 $q,s$ 分别换成 Gram 矩阵 $Q,S\succeq0$，则总积分约束和目标左积分都是 $Q,S$ 的线性函数。因此 $\lambda_r(u)$ 是精确实 SDP：偶数 $r=2k$ 时两块的阶为 $k+1,k$（$k=0$ 时省略第二块），奇数 $r=2k+1$ 时两块阶均为 $k+1$；不是用低阶 SOS 近似非负锥。

例如 $\lambda_0(u)=u$；又因对 $p=\alpha+\beta x$ 有
$$
\int_0^up-u^2\int_0^1p=\alpha u(1-u)\ge0,
$$
且 $p=x$ 取等号，所以 $\lambda_1(u)=u^2$。

## 3. 单侧退化的上下界与对数增长率

采用 [Kovrijkine, arXiv:math/0012186v1](https://arxiv.org/pdf/math/0012186) 第 5 页所引单位区间 Remez 形式，并经仿射缩放：若 $I$ 的长度为 $L$，$E\subset I$ 可测且测度为正，则
$$
\sup_I|P|\le\left(\frac{4L}{|E|}\right)^{\deg P}\sup_E|P|.
$$

**定理 2.** 对任意 $0<u<1$ 和 $r\ge0$，
$$
\boxed{\quad \frac u2\left(\frac u8\right)^r
\le\lambda_r(u)\le u^{r+1}.\quad}
$$

**证明。** 上界取 $p=(r+1)x^r$。下界设 $p$ 总质量为 $1$、左质量为 $b$。在 $J=[0,u]$ 上定义
$$
E=\{x\in J:p(x)\le2b/u\}.
$$
其补集测度至多 $u/2$，故 $|E|\ge u/2$；总质量为 $1$ 又给 $\sup_{[0,1]}p\ge1$。Remez 不等式于是给出
$$
1\le(8/u)^r(2b/u),
$$
即所求下界。证毕。

结合定理 1，当 $0<b<u$ 时，任意允许次数 $d$ 满足
$$
d\ge1+\frac{\log(u/(2b))}{\log(8/u)}.
$$
另一方面，取 $r=\lceil\log b/\log u\rceil-1$，则 $u^{r+1}\le b<u$，显式插值
$$
F(x)=(1-\mu)x+\mu x^{r+1},\qquad
\mu=\frac{u-b}{u-u^{r+1}}\in[0,1)
$$
满足全部三个节点且严格递增。因此
$$
\delta\le\left\lceil\frac{\log b}{\log u}\right\rceil.
$$
反射处理 $b>u$。特别地，固定 $u$ 时有
$$
\delta((0,u,1),(0,b,1))=\Theta_u(\log(1/b))
\qquad(b\downarrow0).
$$

## 4. 任意点列的逐间隙证书

设 $X=(x_1<\cdots<x_t)$ 和目标 $A=(a_1<\cdots<a_t)$，记
$$
L=x_t-x_1,\quad H=a_t-a_1,\quad h_j=x_{j+1}-x_j,\quad
\beta_j=\frac{a_{j+1}-a_j}{H}.
$$
若存在次数 $d$ 的严格单调插值 $F$，令 $q=F'/H$、$r=d-1$。则 $q\ge0$、$\int_Iq=1$，且第 $j$ 段质量为 $\beta_j$。在该段取 $q\le2\beta_j/h_j$ 的子集 $E$，仍有 $|E|\ge h_j/2$；同时 $\sup_Iq\ge1/L$。同一 Remez 推导给出
$$
\boxed{\quad
\beta_j\ge\frac{h_j}{2L}\left(\frac{h_j}{8L}\right)^{d-1},
\qquad
 d\ge1+\max_{1\le j<t}
 \frac{\log(h_j/(2L\beta_j))}{\log(8L/h_j)}.\quad}
$$
对数非正的项可舍弃，并保留平凡界 $d\ge1$。

这些公式可逐输入评价 M44 的次数，但要把它们用于 5-局域主问题，仍须另行控制谱目标的间隙质量比；本文没有建立这种控制，也没有反向 LMI 尺寸不等式。
