# M96｜拉格朗日矩公共核：每边两平方的半维共同空间

## 0. 范围与结论

取任意 $t\ge4$ 个不同实数 $E=\{a_1<\cdots<a_t\}$，并令
$$P_E=\operatorname{conv}\{(a_i,a_i^2):1\le i\le t\}.$$
本文只使用实数、实对称 PSD 因子；不要求关于输入连续，也不要求统一公式。结论是：

1. 有一个共同的实函数空间 $V\subset\mathbb R^E$，
   $$\dim V=d+3=\left\lfloor\frac{t+3}{2}\right\rfloor,$$
   使 $P_E$ 的每一条边函数限制到 $E$ 后都是 $V$ 中至多两个函数的平方和。这里
   $$r=t-2,\qquad d=\left\lfloor\frac{r-1}{2}\right\rfloor.$$
   因而 M10 意义下的共同平方维数满足 $b(E)\le d+3$，并给出一个同阶实 LMI。这是 M24 的 $(t-1)$ 维、每边两平方构造的加强，但维数仍是 $\Theta(t)$，不优于 M15 的渐近阶，**不改变 $R_n$ 或 $B_n$ 的区间**。
2. 在本文明确界定的“交替导数插值 + 多项式特征 + 仅用拉格朗日矩恒等式认证公共核”接口中，上述维数是精确最优值。任何此接口的证书都有 $\dim V\ge d+3$。所以对 $t=2^n$，该接口本身仍需要 $2^{\Omega(n)}$ 维，不能证明次指数性。第 5 节准确给出这个量词；它不声称排除任意 PSD 分解，也不声称排除额外偶然正交关系。

关键的新恒等式是：在任意 $r$ 个不同实节点上插值 $|p'(x_i)|$ 的特定多项式恒正，并且次数恰为 $2d$。

## 1. 交替导数插值多项式

设 $x_1<\cdots<x_r$，$r\ge2$，写
$$p(x)=\prod_{k=1}^r(x-x_k),$$
并定义
$$\boxed{h(x)=\sum_{i=1}^r(-1)^{r-i}\prod_{k\ne i}(x-x_k).}\tag{1}$$

### 引理 1（节点值、精确次数与全局正性）

$h$ 是次数不超过 $r-1$ 的插值多项式，满足
$$h(x_i)=|p'(x_i)|\qquad(1\le i\le r).\tag{2}$$
此外
$$\deg h=2d,\qquad d=\left\lfloor\frac{r-1}{2}\right\rfloor,\tag{3}$$
且 $h(x)>0$ 对所有 $x\in\mathbb R$ 成立。

**证明。** 在节点处，和式只剩一项，直接得到 (2)。$x^{r-1}$ 的系数为 $\sum_i(-1)^{r-i}$：$r$ 为奇数时等于 $1$，$r$ 为偶数时等于 $0$。当 $r$ 为偶数时，$x^{r-2}$ 的系数为
$$\sum_i(-1)^{r-i}x_i=(x_r-x_{r-1})+\cdots+(x_2-x_1)>0.$$
这证明了 (3)，且最高次系数总为正。

再证全局正性。固定一个非节点 $x$，设 $x_l<x<x_{l+1}$，其中 $0\le l\le r$，并理解 $x_0=-\infty,x_{r+1}=+\infty$。由 (1)，
$$\frac{h(x)}{p(x)}=\sum_{i=1}^r\frac{(-1)^{r-i}}{x-x_i}.\tag{4}$$
记 $\sigma_i=(-1)^{r-i}$，则 $\operatorname{sgn}p(x)=\sigma_l$（$\sigma_0=(-1)^r$）。把和式分成 $i\le l$ 与 $i>l$ 两部分。

对 $i\le l$，令 $y_i=1/(x-x_i)>0$。数列 $y_1<\cdots<y_l$ 严格递增，并且
$$\sum_{i=1}^l\frac{\sigma_i}{x-x_i}
=\sigma_l\sum_{i=1}^l(-1)^{l-i}y_i\ge0;$$
从右端逐项配对（若剩一项，则它也为正）即见最后一个括号为非负；该侧非空时它严格为正。对 $i>l$，令 $z_i=1/(x_i-x)>0$，则 $z_{l+1}>\cdots>z_r$，并且
$$\sum_{i=l+1}^r\frac{\sigma_i}{x-x_i}
=\sigma_l\sum_{i=l+1}^r(-1)^{i-l-1}z_i\ge0,$$
这次从左端逐项配对；该侧非空时同样严格为正。两侧至少一侧非空，因此 (4) 右端与 $\sigma_l$ 同号，故 $h(x)>0$。节点处由 (2) 也有 $h(x_i)>0$。证毕。$\square$

由于 $h$ 是实一元正多项式且次数为 $2d$，存在实多项式 $f,g$，使
$$\boxed{h=f^2+g^2,\qquad \deg f,\deg g\le d.}\tag{5}$$
为自包含起见，将 $h$ 写成正常数乘以 $(x-z_\nu)(x-\bar z_\nu)$ 的乘积；因 $h>0$，没有实根。取 $F=\sqrt c\prod_\nu(x-z_\nu)$，则 $h=|F|^2=(\Re F)^2+(\Im F)^2$，即得 (5)。

## 2. 拉格朗日矩恒等式

仍用 $p(x)=\prod_{k=1}^r(x-x_k)$。对任意次数不超过 $r-1$ 的多项式 $Q$，拉格朗日插值给出
$$Q(x)=\sum_{i=1}^rQ(x_i)\frac{p(x)}{(x-x_i)p'(x_i)}.$$
比较首项系数得
$$\sum_{i=1}^r\frac{x_i^k}{p'(x_i)}=
\begin{cases}
0,&0\le k\le r-2,\\
1,&k=r-1.
\end{cases}\tag{6}$$
特别地，若 $\deg f\le d$ 且 $0\le l\le L:=r-2-d$，则 $\deg(x^lf)\le r-2$，所以
$$\sum_{i=1}^r\frac{x_i^lf(x_i)}{p'(x_i)}=0.\tag{7}$$

## 3. 全谱共同两平方证书

采用 M10 的边函数
$$q_j(z)=(z-a_j)(z-a_{j+1})\quad(j<t),\qquad q_t(z)=(z-a_1)(a_t-z).$$
令 $\omega(z)=p_E(z)=\prod_{k=1}^t(z-a_k)$，并定义
$$\eta_i=(-1)^{t-i}|\omega'(a_i)|^{-1/2}
=\operatorname{sgn}(\omega'(a_i))\,|\omega'(a_i)|^{-1/2}.\tag{8}$$
固定
$$L=r-2-d=\left\lfloor\frac{r-2}{2}\right\rfloor,$$
并定义共同空间
$$\boxed{V=\left\{\phi:E\to\mathbb R:\ \sum_{i=1}^t\eta_i a_i^l\phi(a_i)=0\quad(0\le l\le L)\right\}.}\tag{9}$$

### 定理 2

对每个 $j=1,\ldots,t$，存在 $F_{j,1},F_{j,2}\in V$，使
$$q_j(a_i)=F_{j,1}(a_i)^2+F_{j,2}(a_i)^2\qquad(1\le i\le t).\tag{10}$$
并且 $\dim V=d+3=\lfloor(t+3)/2\rfloor$。

**证明。** 固定边 $j$，令其两个零点组成 $Z_j$，令 $T=E\setminus Z_j$，并用同一顺序写 $T=\{x_1<\cdots<x_r\}$。对 $T$ 使用第 1 节的 $p_T,h_T,f_T,g_T$。对 $x\in T$ 简写 $q(x)=q_j(x)>0$，并令
$$\alpha_x=\sqrt{\frac{q(x)}{h_T(x)}}>0.$$
定义
$$F_{j,1}(z)=\begin{cases}\alpha_zf_T(z),&z\in T,\\0,&z\in Z_j,\end{cases}\qquad
F_{j,2}(z)=\begin{cases}\alpha_zg_T(z),&z\in T,\\0,&z\in Z_j.\end{cases}$$
由 $h_T=f_T^2+g_T^2$ 及 $h_T(x)=|p_T'(x)|$ 立即得到 (10)。

还需证明这两个函数属于 $V$。无论边是下边还是首尾上边，都有
$$\omega'(x)=\varepsilon_jq(x)p_T'(x),\qquad x\in T,$$
其中 $\varepsilon_j=1$（下边）或 $-1$（首尾边）。于是 $q(x)h_T(x)=|\omega'(x)|$，并且
$$\alpha_x\eta_x
=\sqrt{\frac{q(x)}{h_T(x)}}\,
\frac{\operatorname{sgn}\omega'(x)}{\sqrt{q(x)h_T(x)}}
=\frac{\varepsilon_j}{p_T'(x)}.\tag{11}$$
所以，对 $0\le l\le L$ 和 $F=F_{j,1}$（$F_{j,2}$ 同理），
$$\sum_{a\in E}\eta_a a^lF(a)
=\varepsilon_j\sum_{x\in T}\frac{x^lf_T(x)}{p_T'(x)}=0,$$
最后一步就是 (7)。因此 $F_{j,1},F_{j,2}\in V$。

最后，(9) 的 $L+1$ 个关系是 Vandermonde 矩阵的前 $L+1$ 列乘以非零对角权 $\eta_i$，故相互独立。其个数为
$$L+1=r-1-d=\left\lfloor\frac r2\right\rfloor,$$
从而 $\dim V=t-(L+1)=d+3$；按 $r$ 的奇偶展开即 $d+3=\lfloor(t+3)/2\rfloor$。证毕。$\square$

$t=4,5$ 时维数分别为 $3,4$，与已知最小值一致；$t=6$ 时本构造给 $4$ 维，而 M24 的超平面给 $5$ 维。

## 4. LMI、辅助维数及连续性量词

取 $V$ 的基 $b_1,\ldots,b_s$，$s=d+3$，令 $U_i=u(a_i)u(a_i)^T$，其中 $u(a_i)=(b_1(a_i),\ldots,b_s(a_i))^T$。定理 2 给每边一个秩至多 $2$ 的 PSD Gram 矩阵 $W_j$，使
$$q_j(a_i)=\operatorname{Tr}(U_iW_j).$$
由 M3/M10 的标准转换得到实对称 PSD 松弛，矩阵阶 $s=d+3$。若 $\operatorname{span}\{U_i\}$ 的维数为 $u$，则可取辅助变量数 $m=u-3\le s(s+1)/2-3$；实际 $u$ 可以更小。这里没有声称 $m=s-3$，因为外积 $U_i$ 的张成可以大于 $V$ 的维数。

所有系数均为实代数数；对固定有序谱可作有限分支选择。构造不要求这些分支随输入连续，也没有关于整族连续代表或系数字段的断言。它适用于任意 Hermitian 的有限不同谱，当然包括 5-局域输入，但阶数 $\Theta(t)$ 和上述辅助界均不改善现有主区间。

## 5. 同一接口的严格维数下限

下面精确说明被排除的接口。对每边的 $T$：

* 用实多项式特征 $f_{T,\nu}$ 组成 $B_T=\sum_\nu f_{T,\nu}f_{T,\nu}^T$，并要求 $\operatorname{diag}B_T=(|p_T'(x)|)_{x\in T}$；
* 用 (9) 中首段矩向量 $\eta_x x^l$（$0\le l\le L$）作公共零核；
* **零核关系的认证只允许使用 (6) 的初等拉格朗日矩恒等式**，即对每个特征和每个 $l$ 要求 $\deg f_{T,\nu}+l\le r-2$。

令 $D$ 为所有边、所有特征的最大次数。第三个条件给出 $L+D\le r-2$（可在达到 $D$ 的那一边检查）。另一方面，$H_T=\sum_\nu f_{T,\nu}^2$ 在 $r$ 个节点上与 $h_T$ 相同。若 $D<d$，则 $H_T-h_T$ 是次数至多 $r-1$ 的多项式却有 $r$ 个不同零点，故恒等；这与 $\deg h_T=2d$ 矛盾。因此 $D\ge d$，进而
$$\dim V\ge t-(L+1)\ge D+3\ge d+3.$$
定理 2 用 $D=d$ 和两个特征达到等号，所以该接口的最优共同维数恰为 $d+3$。

特别地，这一接口在 $t=2^n$ 时下界为 $2^{n-1}+O(1)$，不可能用来证明 $2^{o(n)}$，也不可能渐近优于 M15 的 $O(t^{1/3})$。这不是任意 PSD 因子或任意函数空间的下界；若允许依赖特殊节点的额外偶然正交关系，或放弃交替导数插值/多项式特征结构，本小节的排除结论不适用。

## 6. 可运行核验

`verify-lagrange-common-kernel.py` 使用 SymPy 精确完成三类检查：

1. 对多组任意整数节点验证 (1)–(3)，并用精确实根隔离验证 $h$ 无实根；
2. 对 $r=2,3,4$ 显式构造 (5) 并验证节点值、次数和矩恒等式；
3. 对 $t=4,5,6$ 的全部下边及首尾边验证 (10) 和公共零核关系，并核对维数公式。

脚本的输出是代数核验，不是正性定理或维数定理的证明来源；完整证明只依赖第 1–5 节。
