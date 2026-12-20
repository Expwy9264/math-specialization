# M26｜实秩三使缩放互信息下界封顶

## 结论

对任意有限谱 $E=\{a_1<\cdots<a_t\}$，$t\ge3$，沿用 [M3](<03-spectral-moments.md>)的谱矩多边形松弛矩阵 $S(E)$。任选正对角矩阵 $D_r,D_c$，将
$$P=\frac{D_rS(E)D_c}{\sum_{ij}(D_rS(E)D_c)_{ij}} \tag{1}$$
看作联合分布。则恒有
$$\boxed{2^{I(X:Y)}\le3.} \tag{2}$$
这里 $(X,Y)$ 按 $P$ 分布，信息以比特计。常数 $3$ 与该缩放无关。

Riazanov–Vyalyi 的 [Fact 3.1](https://arxiv.org/html/1704.06507v1#S3.SS1) 给出复 Hermitian PSD 秩下界 $\operatorname{rank}^{\mathbb C}_{\rm psd}P\ge2^{I(X:Y)}$，其实 PSD 分解仍是它允许的特殊情形。因此沿“寻找最优正行列缩放，再用互信息或相应量子通信下界证明实 PSD 阶增长”的路线，所得数值下界也不可能超过 $3$，更不可能产生随 $n$ 增长的指数下界。

这不是 $s(E)\le3$ 的上界：实际最小阶可以大于 3。被封顶的是该下界泛函本身，而不是矩阵的 PSD 秩。

## 1. 松弛矩阵的秩恒为三

下边列为
$$q_j(a_i)=a_ja_{j+1}-(a_j+a_{j+1})a_i+a_i^2\qquad(j<t),$$
首尾上边列为
$$q_t(a_i)=-a_1a_t+(a_1+a_t)a_i-a_i^2.$$
故 $S(E)=UV$，其中左因子第 $i$ 行为 $(1,a_i,a_i^2)$，$\operatorname{rank}S(E)\le3$。前三行给出非零 Vandermonde 行列式，也可直接取前三行、前三列的单个非零反对角乘积子式，所以秩恰为 $3$。正对角行列缩放和除以总质量都保持这个秩。

定理于是由下面的一般事实得到：任意实秩为 $r$ 的联合分布矩阵都满足 $2^{I(X:Y)}\le r$。下面写出其证明，以免把缩放自由度混进计数。

## 2. 实秩对任意联合分布的互信息上界

设 $M=(m_{ij})\ge0$ 是总质量为 1 的联合分布，$\operatorname{rank}M=r$。若非零行数大于 $r$，选一组线性相关的非零行，使 $\sum_i\alpha_i m_{i\cdot}=0$ 且 $\alpha\ne0$。非负性保证这些系数有正有负。令这些行经扰动为
$$m_{ij}^\varepsilon=m_{ij}(1+\varepsilon\alpha_i),$$
其余行不变。使所有因子 $1+\varepsilon\alpha_i$ 非负的最长闭区间含 $\varepsilon=0$，且左右端点异号；在任一端点至少一行变为零整行。由线性关系，列和 $q_j$ 不变，行和变为 $p_i(1+\varepsilon\alpha_i)$，总质量仍为 1。

互信息的改变可精确计算，而不是只算导数。因为 $q_j^\varepsilon=q_j$、$p_i^\varepsilon=p_i(1+\varepsilon\alpha_i)$，
$$\frac{m_{ij}(1+\varepsilon\alpha_i)}{p_i(1+\varepsilon\alpha_i)q_j}
=\frac{m_{ij}}{p_iq_j}$$
在扰动行的非零位置上成立，零项按通常约定处理。于是
$$I(M^\varepsilon)-I(M)
=\varepsilon\sum_{i,j}\alpha_i m_{ij}
 \log_2\frac{m_{ij}}{p_iq_j}
=:\varepsilon\Lambda. \tag{3}$$
它关于 $\varepsilon$ 是仿射函数。在左右端点中必有一个使左边不减小；取该点可严格减少非零行数而不降低互信息。有限次后，得到一个至多 $r$ 个非零行的联合分布 $\widetilde M$，且 $I(M)\le I(\widetilde M)$。此时第一变量的支撑至多有 $r$ 个点，故
$$I(M)\le I(\widetilde M)\le H(\widetilde X)\le\log_2r.$$
因此 $2^{I(M)}\le r$，§1 给出 (2)。

## 3. PSD 下界的精确封顶和量词

对 (1) 的任意缩放，PSD–互信息不等式给 $2^I\le\operatorname{rank}_{\rm psd}^{\mathbb C}P$。与 (2) 结合只能说明这个具体下界值至多 3；即使使用较弱的实对称二侧测量论证，得到 $2^{I/2}\le s$，也仍只有 $\sqrt3$ 量级的封顶。无论采用哪一种已发表形式，均不可能越过常数屏障。

所以 [M8](<08-local-algebraic-rank.md>)的对角或有限块型下界、[M18](<18-basis-tradeoff.md>)的基组权衡、[M19](<19-local-spectral-dimension.md>)的超越次数下界，以及其他代数方法不能被本结论替代或反驳。它只是严格排除了缩放互信息这一特定路线。对单个 5 局部矩阵的完整 $R_n,B_n$ 次指数问题仍未解决。

## 外部原定理的核验

PSD–互信息步骤引用 Andrii Riazanov、Mikhail Vyalyi，[*Exploring the bounds on the positive semidefinite rank*，Fact 3.1](https://arxiv.org/html/1704.06507v1#S3.SS1)。同文 [Theorem 4.1](https://arxiv.org/html/1704.06507v1#S4.Thmthm1) 正是 §2 的一般互信息上界；本文已独立重证其行消元细节，本文的新适用结论是把它与谱矩松弛矩阵恒秩 3 结合。
