# M106｜正原子 power-sum 参数化的辅助维数刚性

## 0. 结论与严格范围

固定 $t\ge3$ 个互异实数 $\lambda_1,\dots,\lambda_t$，记
$$P=\operatorname{conv}\{(\lambda_i,\lambda_i^2):1\le i\le t\}.$$
本文研究 M102/M104 的如下参数化，而不研究任意 LMI。取次数小于 $t$ 的实多项式
$$c(T;x,y,u)=\alpha(T;x,y)+\sum_{j=1}^m u_j\kappa_j(T),$$
其中：

1. $\alpha$ 关于 $(1,x,y)$ 是线性的，且对任意 $(x,y)$，
   $$\sum_i c(\lambda_i;x,y,0)(1,\lambda_i,\lambda_i^2)=(1,x,y);$$
2. 每个 $\kappa_j$ 都属于
   $$\mathcal N=\{\kappa\in\mathbb R[T]_{<t}:\tau(\kappa)=\tau(T\kappa)=\tau(T^2\kappa)=0\},\qquad
   \tau(g)=\sum_i g(\lambda_i);$$
3. $m=\dim\operatorname{span}\{\kappa_j\}$，即已删去线性相关的辅助方向。

称此参数化具有**正原子顶点原像**，若对每个 $a=1,\dots,t$，都存在实数 $u^{(a)}$，使得
$$c(\lambda_i;\lambda_a,\lambda_a^2,u^{(a)})\ge0\qquad(1\le i\le t).$$
这正是 M102/M104 证明精确投影时使用的原像形式：非负系数 $c(\lambda_i)$ 与秩一因子 $U_i$ 相乘后求和。

**定理（正原子刚性）。** 上述参数化若具有正原子顶点原像，则
$$\boxed{m\ge t-3.}$$
更强地，令
$$\mathscr C=\operatorname{span}_{\mathbb R}\{\alpha_0,\alpha_1,\alpha_2,\kappa_1,\dots,\kappa_m\},$$
其中 $\alpha=\alpha_0+x\alpha_1+y\alpha_2$，则必有
$$\mathscr C=\mathbb R[T]_{<t},\qquad \operatorname{span}\{\kappa_j\}=\mathcal N,\qquad m=t-3.$$
反之，若 $\mathscr C=\mathbb R[T]_{<t}$，则不仅每个顶点，而且每个 $(x,y)\in P$ 的每一个非负原子表示都能由该参数化实现。

因此，在保留正原子顶点原像的 M102/M104 接口内，$t-3$ 不是可经 Carathéodory、Richter–Tchakaloff 原子消减或 Hankel 平坦延拓继续压缩的辅助维数；它就是精确维数。增加每条边的平方项数不改变此结论。

**范围。** 这不是任意精确 power-sum 铅笔的辅助数下界，因为一般精确投影可以只有带符号的 $c(\lambda_i)$ 或非原子 PSD 顶点原像。它更不是任意实 LMI 的辅助数或阶数下界。结论不改善 M15 的 $O(t^{1/3})$ 阶，也不改变 $R_n,B_n$。

## 1. 证明

### 1.1 顶点的非负矩表示必为 Lagrange 基

固定顶点 $a$，简写 $c^{(a)}(T)=c(T;\lambda_a,\lambda_a^2,u^{(a)})$，并令 $\beta_i=c^{(a)}(\lambda_i)\ge0$。由假设的前三个矩关系，
$$\sum_i\beta_i=1,\qquad \sum_i\beta_i\lambda_i=\lambda_a,\qquad
\sum_i\beta_i\lambda_i^2=\lambda_a^2.$$
于是
$$\sum_i\beta_i(\lambda_i-\lambda_a)^2
=\sum_i\beta_i\lambda_i^2-2\lambda_a\sum_i\beta_i\lambda_i
+\lambda_a^2\sum_i\beta_i=0.$$
每一项均非负，故 $\beta_i=0$ 对 $i\ne a$ 成立，再由总质量为一得 $\beta_a=1$。

由于 $\deg c^{(a)}<t$，它在 $t$ 个节点上的取值唯一确定它，故
$$c^{(a)}(T)=\ell_a(T):=\prod_{i\ne a}\frac{T-\lambda_i}{\lambda_a-\lambda_i}.$$
注意 $\ell_a$ 通常只有实系数，并不因输出铅笔是 $K$-有理的而属于 $K[T]$；这里对辅助值 $u^{(a)}$ 取实数，所以不发生“不可约 $f$ 的 Lagrange 基必须属于 $K[T]$”这一错误推论。

### 1.2 全部 Lagrange 基迫使函数空间满维

由 $c^{(a)}=\alpha(\cdot;\lambda_a,\lambda_a^2)+u^{(a)}$ 方向的 $\mathcal N$ 中元素，知 $\ell_a\in\mathscr C$。对全部 $a$ 均如此。

多项式 $\ell_1,\dots,\ell_t$ 是 $\mathbb R[T]_{<t}$ 的基：若 $\sum_a\gamma_a\ell_a=0$，在 $\lambda_b$ 处求值即得 $\gamma_b=0$。所以
$$t=\dim\operatorname{span}\{\ell_a\}\le\dim\mathscr C\le m+3,$$
即 $m\ge t-3$。

另一方面， Vandermonde 秩给出 $\dim\mathcal N=t-3$。明确地说，映射
$$\mathbb R[T]_{<t}\to\mathbb R^3,\qquad \kappa\mapsto(\tau(\kappa),\tau(T\kappa),\tau(T^2\kappa))$$
在幂 $1,T,T^2$ 上的 $3\times3$ 子块为 $(\tau(T^{a+b}))_{0\le a,b\le2}$；它等于一个 Vandermonde 矩阵与其转置的乘积，故非奇异。因此该映射满秩，核维数为 $t-3$。

当 $m\ge t-3$ 且 $\kappa_j\in\mathcal N$ 时，必有 $m=t-3$ 且这些 $\kappa_j$ 张成 $\mathcal N$。再由上述包含关系及维数，$\mathscr C=\mathbb R[T]_{<t}$。

### 1.3 反向命题

若 $\mathscr C=\mathbb R[T]_{<t}$，同一维数论证给出 $\operatorname{span}\{\kappa_j\}=\mathcal N$。任取 $(x,y)\in P$ 及其任意非负原子表示
$$\beta_i\ge0,\qquad \sum_i\beta_i(1,\lambda_i,\lambda_i^2)=(1,x,y).$$
令 $\beta(T)$ 是次数小于 $t$、在 $\lambda_i$ 取 $\beta_i$ 的插值多项式。则 $\beta-\alpha(\cdot;x,y)$ 的前三个矩为零，故属于 $\mathcal N$，可由 $\kappa_j$ 表示。于是存在 $u$ 使 $c(T;x,y,u)=\beta(T)$。特别地，逐点 Carathéodory 所选的三原子表示也能实现，但实现所有顶点所需的统一线性空间不能缩小。证毕。$\square$

## 2. 对原子消减和平坦延拓的精确影响

在齐次矩空间 $\mathbb R^3$ 中，锥 Carathéodory 定理确实允许把每个固定点的非负表示稀疏化为至多三个原子。Richter–Tchakaloff 或 Hankel 平坦延拓也能在**固定一个测度**后减少原子。然而这些定理是逐点量词。M102/M104 的 $u$ 是一个统一仿射坐标；若保留正原子顶点原像，则第 1 节要求同一个 $\mathscr C$ 包含全部 $t$ 个 $\ell_a$。逐点稀疏性与统一函数空间满维并不矛盾，但前者不能推出后者可降维。

每边使用 $k$ 个平方只改变对偶边因子 $W_e$ 的秩，不改变本节对 $c$ 的约束。因此“增加 $k$，再用原子消减压缩辅助数”的路线在此接口中没有可用自由度。Slater 点也不增加维数：在质心取 $\beta_i=1/t$，相应 $c$ 为常数 $1/t$，它已包含在上述完整参数化中；M104 的全列秩评价矩阵与正权再给出严格正定性。

若允许带符号的顶点系数，第 1.1 节的方差论证失效；若只要求某个 PSD 原像而不要求 $\sum_i\beta_iU_i$ 的非负原子形式，也不能推出 $\ell_a\in\mathscr C$。这两种更宽模型均不在本定理内。

## 3. 对主问题的非影响

本结果只确定正原子 power-sum 接口的辅助维数，未给出更低矩阵阶，也未证明任意 LMI 的辅助数下界。M15 的 $(O(t^{1/3}),O(t^{2/3}))$ 构造不属于这个单一 power-sum、正原子参数化，所以 $t^{2/3}<t-3$ 不与本定理冲突。M104 的阶仍为 $\Theta(t)$，不改善 M15 的任意实渐近，亦仅属 $K$-有理接口内的精确性说明。主区间
$$c_0n^{5/4}\le R_n\le C2^{n/3},\qquad
c_1n^{5/3}\le B_n\le24\,2^{n/2}$$
不变。

## 4. 可运行核验

同目录脚本 `verify-atomic-rigidity.py` 对 $t=4,\dots,10$ 的非等距整数节点使用 SymPy 精确有理运算：

1. 构造 M102/M104 的 $\alpha$ 和 $\mathcal N$，检查全部矩关系、$\dim\mathcal N=t-3$ 及 $\operatorname{rank}(\alpha_0,\alpha_1,\alpha_2,\mathcal N)=t$；
2. 对每个顶点构造 $\ell_a$，精确求出辅助系数，并检查相应 $c$ 等于 $\ell_a$，其全部节点值非负且恰为 Dirac 向量；
3. 核对证明中的全部秩等式。

运行：
```bash
python3 verify-atomic-rigidity.py
```
输出存于 `verify-atomic-rigidity-output.txt`，末行为：
```text
PASS: exact moment, Lagrange-vertex, full-rank, and nonnegative Dirac checks
```
这些有限检查不替代第 1 节的全称证明。
